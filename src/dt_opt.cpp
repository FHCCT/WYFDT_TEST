#include "dt.h"
#include "dt_flip_workspace.h"
#include "dt_refinement_guard.h"
#include "dt_geometry_guard.h"
#include <deque>
#include <tuple>
#include <exception>
#include <limits>
#include <stdexcept>
#include "spdlog/sinks/null_sink.h"


namespace {
// SmallVector (MEMORY_POOL) has no copy constructor.
template<class Array>
Array copyMeshArray(const Array& src) {
    Array dst;
    dst.reserve(src.size());
    for (size_t i = 0; i < src.size(); ++i) dst.push_back(src[i]);
    return dst;
}

int optPlanarDegree = 8; // Internal tuning; <=0 disables the planar insertion sweep.
constexpr size_t maxQualityCandidates = 200000; // Per-round quantile budget; equal-quality ties are retained.
constexpr double boundarySurfaceAngleAllowance = 0.1; // degrees, quality-driven mode only
constexpr double topologyShortEdgeRatio = 1.0 / 200.0;
// Candidate length relative to the poor seed cell's longest edge. The
// collapse still validates actual cavity quality, sizes and geometry.
constexpr double qualityCollapseShortEdgeRatio = 0.35;
constexpr double qualityCollapseSeedAngle = 3.0;
constexpr double qualityCollapseSeedJacobian = 0.01;
constexpr double topologyInsertionRetryVolumeRatio = 0.5;
// Retry only after the original insertion fails; callers preserve local bounds.
int insertWithVolumeRetry(DT& mesh, int node, std::vector<int>& seeds,
    int info, double retryMinVolume, std::array<int, 2> midpointEdge = {{-1, -1}}, bool fixedEdgePoint = false) {
    const int result = mesh.BW_insert_vertex(node, seeds, info, -1, midpointEdge, fixedEdgePoint);
    if (result == 1 || !(retryMinVolume < mesh.minVolume_bw)) return result;
    struct RestoreVolume {
        double& value;
        double saved;
        ~RestoreVolume() { value = saved; }
    } restore{mesh.minVolume_bw, mesh.minVolume_bw};
    mesh.minVolume_bw = retryMinVolume;
    return mesh.BW_insert_vertex(node, seeds, info, -1, midpointEdge, fixedEdgePoint);
}
double shortBoundaryCollapseTolerance(DT& mesh, int pa, int pb, const std::vector<int>& shell);
bool hasValidCollapseLink(DT& mesh, int a, int b, const std::vector<int>& starA,
    const std::vector<int>& starB, const std::vector<int>& shell);
}

//-------------------------mesh improvement-------------------------
/* optlevel info
*  0:Don't improvement
*  Reduction of maximum dihedral
*  1: volume-Side ratio
*  2: volume-Side ratio + Angle
*  3: volume-Side ratio + Angle + Jacobian
*  4:
*  5:
*  7:quickly opt
*  10:Vbase
*  11:Abase
*  12:Lap
*  13:CPT
*  14:ODT
*  15:UVAT
*  99:Volume skewness above 0.9 only
*/
int DT::MeshImprove(Args& args) {
    infolevel = std::max(0, std::min(2, args.infolevel));
    meshLogger->set_level(infolevel == 0 ? spdlog::level::err :
        infolevel == 1 ? spdlog::level::info : spdlog::level::debug);
	if (args.optlevel == 0)
		return 0;
	if (infolevel > 0)
		meshLogger->debug("Mesh improve start");

    MeshStageLog stageLog(*this, "Optimization", 1, MeshStageSummary::MeshChange);
	if (!improve_init(args))
		return 0;

	if (args.optlevel == 1 || args.optlevel == 2 || args.optlevel == 3) {
		//Traditional boundary constrain optimization
		TraditionalOptPass(args);
	}
	else if (args.optlevel == 99) {
        VolumeSkewnessOptPass(args);
    }
    else if (args.optlevel == 5) {
        // Orthogonal quality; boundary motion still follows args.constrain.
		OrthogonalityOptPass(args);
	}
	else if (args.optlevel == 7) {
		//quickly opt,modify bnd
		QuicklyOptPass(args);
	}
	else if (args.optlevel == 8) {
		//quickly flip, Coarse
		QuicklyOptCoarsePass(args);
	}
	else if (args.optlevel == 9) {
		//sizecontrol by anisotropic size
		OptbyAnisotropicPass(args);
	}
	else if (args.optlevel >= 10 && args.optlevel <= 15) {
		//for volume&angle uniform paper
		return VolumeImprovePass(args);
	}
	else {
		meshLogger->warn("This optimization method is awaiting development... ...");
	}
    if (infolevel > 0 && (rectangularPairedSplits || rectangularPairFailures || rectangularRedirectedSplits))
        meshLogger->info("Rectangle matched splits: redirected={} inserted={} rejected={}",
            rectangularRedirectedSplits, rectangularPairedSplits, rectangularPairFailures);


	return 0;
}

int DT::improve_init(Args& args) {
    if (!std::isfinite(args.optTh) || args.optTh < 0 || args.optTh > 1)
        throw std::invalid_argument("optTh must be a finite quality fraction in [0, 1]");
	//"Initialize Quality Field,3 times should be sufficient.
	improve_step = 1;//tell dt it is improving now;
    size_t physicalCells = 0, livePoints = 0;
    for (int t = 0; t < static_cast<int>(Elems.size()); ++t)
        if (!isDelEle(t) && !isvirtualtet(t) && !ishulltet(t)) ++physicalCells;
    for (int n = 0; n < static_cast<int>(Nodes.size()); ++n)
        if (!isDelNod(n) && n != ghost) ++livePoints;
    // These limits apply only to the newly enabled mixed/interior repairs,
    // and are initialized once, never replenished at the start of a round.
    // Level-one boundary trial meshes must retain their original pure-flip path.
    // In particular they must not recursively enable a new repair algorithm.
    boundaryFlipTrials.clear();
    boundaryAngleRejects.clear();
    boundaryRegionChecks = BoundaryRegionChecks{};
    boundaryQualityTried.clear(); boundaryQualityMetric = -1;
    topologyRepairEnabled = args.optlevel > 1 && args.optlevel != 99; topologyRepairDeferred = false;
    topologyRemeshTrialBudget = topologyRepairEnabled ? std::max<size_t>(8, livePoints / 1000)
        : (args.optlevel == 99 ? std::max<size_t>(128, livePoints / 200) : 0);
    topologyInteriorPointBudget = livePoints / 400;
    topologyInteriorSearchBudget = 6 * topologyInteriorPointBudget;
    topologyInteriorSmoothBudget = 2 * topologyInteriorPointBudget;
    topologyInteriorRescued = 0;
    topologyInteriorCellBudget = physicalCells / 200;


	for (int i = 0; i < EdgSteiner.size(); i++)
		setbndpnt(EdgSteiner[i].first);
	for (int i = 0; i < TriSteiner.size(); i++)
		setbndpnt(TriSteiner[i].first);

	if (!threadsInitialized) initializeDTThreads(*this, args);
	flipnmRecll.reserve(100000);

	// Preserve the serial baseline's reserved slots independently of nthread.
	// Thread-dependent reservation changes IDs used by later candidate scans.
	constexpr int EvacancySize = 100;
	while (Evacancy_thread[0].size() < EvacancySize) {
		int loc = addElem();
		DelEle(loc, 0);
	}

	//printf opt info
	if (infolevel > 0) {
		if (args.optlevel == 8) meshLogger->debug("Opt_level         : Coarsening");
		else meshLogger->debug("Opt_level          : {}", args.optlevel);
		meshLogger->debug("Opt_Loop_num       : {}", args.optloop);
		meshLogger->debug("Opt_Quality_fraction : {}", args.optTh);
		meshLogger->debug("Opt_Angle_strict: {}", args.optanglestrict);
	}

	return 1;
}

bool DT::isBetterSkewQuality(const SkewQuality& before, const SkewQuality& after) {
    if (!after.valid || after.total == 0) return false;
    if (!before.valid) return true;
    if (after.nExtreme > before.nExtreme) return false;
    if (after.nBad < before.nBad) {
        const double worstCap = before.worst >= 0.985
            ? before.worst + 1e-12
            : std::min(0.985, before.worst + 0.02);
        return after.worst <= worstCap;
    }
    if (after.nBad > before.nBad) return false;
    if (after.nExtreme < before.nExtreme) return after.worst <= before.worst + 1e-12;
    if (after.worst > before.worst + 1e-12) return false;
    if (after.n95 < before.n95 && after.excessEnergy <= before.excessEnergy + 1e-14) return true;
    if (after.n95 > before.n95) return false;
    if (after.worst < before.worst - 1e-7 && after.excessEnergy <= before.excessEnergy + 1e-12) return true;
    if (after.excessEnergy < before.excessEnergy - 1e-12 * std::max(1.0, before.excessEnergy)) return true;
    return false;
}

bool DT::isPreferredSkewCandidate(const SkewQuality& best, const SkewQuality& candidate) {
    if (!candidate.valid || candidate.total == 0) return false;
    if (!best.valid || best.total == 0) return true;
    if (candidate.nExtreme != best.nExtreme) return candidate.nExtreme < best.nExtreme;
    if (candidate.nBad != best.nBad) return candidate.nBad < best.nBad;
    if (candidate.n95 != best.n95) return candidate.n95 < best.n95;
    if (std::abs(candidate.worst - best.worst) > 1e-7) return candidate.worst < best.worst;
    const double energyTol = 1e-12 * std::max(1.0, best.excessEnergy);
    if (std::abs(candidate.excessEnergy - best.excessEnergy) > energyTol)
        return candidate.excessEnergy < best.excessEnergy;
    return candidate.average() < best.average() - 1e-12;
}

DT::SkewQuality DT::measureSkewQuality(const std::vector<int>* subset) const {
    SkewQuality q;
    auto addCell = [&](int t) {
        if (t < 0 || t >= static_cast<int>(Elems.size())) return;
        if (Elems[t].info < 0 || Elems[t].geo == virtualID) return;
        if (ghost != -1 && (Elems[t].form[0] == ghost || Elems[t].form[1] == ghost ||
            Elems[t].form[2] == ghost || Elems[t].form[3] == ghost)) return;
        q.addQualityValue(Elems[t].q);
    };
    if (subset) {
        for (int t : *subset) addCell(t);
    } else {
        for (int t = 0; t < static_cast<int>(Elems.size()); ++t) addCell(t);
    }
    return q;
}

namespace {
struct SkewMeshSnapshot {
#ifdef MEMORY_POOL
    SmallVector<Node> nodes;
    SmallVector<Elem> elems;
#else
    std::vector<Node> nodes;
    std::vector<Elem> elems;
#endif
    std::queue<int> nVacancy;
    std::queue<int> eVacancy;
    std::array<std::queue<int>, 128> eVacancyThread;
    std::unordered_map<int, int> geoNum;
    size_t qualityEdgeCollapses = 0;
    size_t interiorRescued = 0;
    size_t interiorPointBudget = 0;
    size_t interiorSearchBudget = 0;
    size_t interiorSmoothBudget = 0;
    size_t interiorCellBudget = 0;
    size_t remeshTrialBudget = 0;
    int tempFlipTime = 0;
    std::vector<std::array<int, 3>> flipRecall;
    std::vector<DT::SusIdleState> idleStates;
    std::unordered_set<int> protectedNodes;
    DT::SkewQuality quality;
    bool valid = false;

    void capture(const DT& mesh, const DT::SkewQuality& q) {
        nodes = copyMeshArray(mesh.Nodes);
        elems = copyMeshArray(mesh.Elems);
        nVacancy = mesh.Nvacancy;
        eVacancy = mesh.Evacancy;
        for (size_t i = 0; i < 128; ++i) eVacancyThread[i] = mesh.Evacancy_thread[i];
        geoNum = mesh.GeoNum;
        qualityEdgeCollapses = mesh.qualityEdgeCollapses;
        interiorRescued = mesh.topologyInteriorRescued;
        interiorPointBudget = mesh.topologyInteriorPointBudget;
        interiorSearchBudget = mesh.topologyInteriorSearchBudget;
        interiorSmoothBudget = mesh.topologyInteriorSmoothBudget;
        interiorCellBudget = mesh.topologyInteriorCellBudget;
        remeshTrialBudget = mesh.topologyRemeshTrialBudget;
        tempFlipTime = mesh.tempfliptime;
        flipRecall = mesh.flipnmRecll;
        idleStates = mesh.susIdleStates;
        protectedNodes = mesh.skewProtectedNodes;
        quality = q;
        valid = true;
    }

    void restoreTo(DT& mesh, bool consume = false) {
        if (!valid) return;
        mesh.Nodes = consume ? std::move(nodes) : copyMeshArray(nodes);
        mesh.Elems = consume ? std::move(elems) : copyMeshArray(elems);
        mesh.Nvacancy = nVacancy;
        mesh.Evacancy = eVacancy;
        for (size_t i = 0; i < 128; ++i) mesh.Evacancy_thread[i] = eVacancyThread[i];
        mesh.GeoNum = geoNum;
        mesh.qualityEdgeCollapses = qualityEdgeCollapses;
        mesh.topologyInteriorRescued = interiorRescued;
        mesh.topologyInteriorPointBudget = interiorPointBudget;
        mesh.topologyInteriorSearchBudget = interiorSearchBudget;
        mesh.topologyInteriorSmoothBudget = interiorSmoothBudget;
        mesh.topologyInteriorCellBudget = interiorCellBudget;
        mesh.topologyRemeshTrialBudget = remeshTrialBudget;
        mesh.tempfliptime = tempFlipTime;
        mesh.flipnmRecll = flipRecall;
        mesh.susIdleStates = consume ? std::move(idleStates) : idleStates;
        mesh.skewProtectedNodes = consume ? std::move(protectedNodes) : protectedNodes;
        if (consume) valid = false;
    }
};
}

int DT::VolumeSkewnessOptPass(Args& args) {
    improve_Metric = VOLUME_SKEWNESS_METRIC;
    minVolume_bw = 1e-16;
    skewProtectedNodes.clear();
    const double improve_goal = skewnessLimit();
    auto logRound = [&](int round, const SkewQuality& q, const SkewRoundStats& stats, double elapsedSec) {
        if (infolevel <= 0) return;
        meshLogger->info(
            "Volume Skewness round {}: count(>{})={}/{} (>0.95={}, >0.99={}) worst={:.3g} avg={:.3f} "
            "energy={:.3e} insert={}/{} localOpt=+{}/-{} time={:.3f}s",
            round, improve_goal, q.nBad, q.total, q.n95, q.nExtreme, q.worst, q.average(),
            q.excessEnergy, stats.insertSuccess, stats.insertAttempts,
            stats.localOptAccepted, stats.localOptRejected, elapsedSec);
    };

    auto isGeometricallyLocked = [&](int t) -> bool {
        const auto& v = Elems[t].form;
        int nBndFaces = 0;
        for (int f = 0; f < 4; ++f) {
            int fv[3], k = 0;
            for (int j = 0; j < 4; ++j) if (j != f) fv[k++] = v[j];
            if (!isBndTri(fv[0], fv[1], fv[2])) continue;
            ++nBndFaces;
            const double* p0 = Nodes[fv[0]].pt;
            const double* p1 = Nodes[fv[1]].pt;
            const double* p2 = Nodes[fv[2]].pt;
            double e01[3], e02[3], e12[3], n[3];
            for (int a = 0; a < 3; ++a) {
                e01[a] = p1[a] - p0[a];
                e02[a] = p2[a] - p0[a];
                e12[a] = p2[a] - p1[a];
            }
            n[0] = e01[1] * e02[2] - e01[2] * e02[1];
            n[1] = e01[2] * e02[0] - e01[0] * e02[2];
            n[2] = e01[0] * e02[1] - e01[1] * e02[0];
            const double area = 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            const double a2 = e01[0] * e01[0] + e01[1] * e01[1] + e01[2] * e01[2];
            const double b2 = e02[0] * e02[0] + e02[1] * e02[1] + e02[2] * e02[2];
            const double c2 = e12[0] * e12[0] + e12[1] * e12[1] + e12[2] * e12[2];
            if (area <= 0) return true;
            const double r2 = a2 * b2 * c2 / (16.0 * area * area);
            const double qFace = area / (0.75 * std::sqrt(3.0) * r2);
            if (exceedsSkewnessLimit(qFace + 1e-9) && qFace - Elems[t].q < 0.015) return true;
        }
        return nBndFaces >= 4;
    };

    // Active-set cleanup operates directly on surviving bad cells and their movable
    // interior vertices, avoiding repeated full-mesh scans/allocations once nBad is small.
    auto runActiveBadCleanup = [&](int maxPasses, int minSmoothToContinue = 1) {
        const auto savedPointBudget = topologyInteriorPointBudget;
        topologyInteriorPointBudget = 0;
        for (int pass = 0; pass < maxPasses; ++pass) {
            std::vector<TopologyCandidate> badCands;
            for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
                if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
                if (!exceedsSkewnessLimit(Elems[t].q)) continue;
                if (isGeometricallyLocked(t)) continue;
                badCands.push_back(topologyCandidate(t));
            }
            if (badCands.empty()) break;
            std::stable_sort(badCands.begin(), badCands.end(), [&](const TopologyCandidate& a, const TopologyCandidate& b) {
                return Elems[a.tet].q < Elems[b.tet].q;
            });
            int topoOps = 0;
            for (auto cand : badCands) {
                if (!topologyCandidateCurrent(cand)) continue;
                if (!exceedsSkewnessLimit(Elems[cand.tet].q)) continue;
                int t = cand.tet;
                if (removebadtet(t, -1) > 0) { ++topoOps; continue; }
                if (topologyCandidateCurrent(cand) && exceedsSkewnessLimit(Elems[cand.tet].q) &&
                    collapsePoorTetShortEdge(cand.tet, 0) > 0) { ++topoOps; }
            }
            // Collect movable interior vertices incident to remaining unlocked bad tets.
            std::unordered_map<int, double> nodeWorst;
            for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
                if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
                if (!exceedsSkewnessLimit(Elems[t].q)) continue;
                if (isGeometricallyLocked(t)) continue;
                for (int v : Elems[t].form) {
                    if (v < 0 || v >= static_cast<int>(Nodes.size()) || v == ghost ||
                        isDelNod(v) || isbndpnt(v) || lockV.count(v) || periodic_P.count(v)) continue;
                    auto it = nodeWorst.find(v);
                    if (it == nodeWorst.end() || Elems[t].q < it->second) nodeWorst[v] = Elems[t].q;
                }
            }
            std::vector<std::pair<double, int>> movable;
            movable.reserve(nodeWorst.size());
            for (const auto& kv : nodeWorst) movable.push_back({kv.second, kv.first});
            std::sort(movable.begin(), movable.end());
            int smoothOps = 0;
            for (const auto& entry : movable) {
                if (smoothInteriorPoint(entry.second) > 0) ++smoothOps;
            }
            if (topoOps == 0 && smoothOps < minSmoothToContinue) break;
        }
        topologyInteriorPointBudget = savedPointBudget;
    };

    auto clusterSignature = [&](const std::vector<int>& cluster) -> uint64_t {
        uint64_t h = 14695981039346656037ULL;
        auto mix = [&](uint64_t v) {
            h ^= v;
            h *= 1099511628211ULL;
        };
        std::vector<std::array<int, 4>> tkeys;
        std::set<int> verts;
        for (int t : cluster) {
            if (t < 0 || t >= static_cast<int>(Elems.size()) || isDelEle(t)) continue;
            std::array<int, 4> k{{Elems[t].form[0], Elems[t].form[1], Elems[t].form[2], Elems[t].form[3]}};
            std::sort(k.begin(), k.end());
            tkeys.push_back(k);
            for (int v : k) verts.insert(v);
            for (int f = 0; f < 4; ++f) {
                const int nb = getNeig(t, f);
                if (nb >= 0 && nb < static_cast<int>(Elems.size()) && !isDelEle(nb) && !isvirtualtet(nb) && !ishulltet(nb)) {
                    for (int nv : Elems[nb].form) verts.insert(nv);
                }
            }
        }
        std::sort(tkeys.begin(), tkeys.end());
        for (const auto& k : tkeys) for (int v : k) mix(static_cast<uint64_t>(v + 1));
        for (int v : verts) {
            mix(static_cast<uint64_t>(v + 1));
            for (int axis = 0; axis < 3; ++axis) {
                uint64_t bits = 0;
                const double val = Nodes[v].pt[axis];
                std::memcpy(&bits, &val, sizeof(bits));
                mix(bits);
            }
        }
        return h;
    };

    // Translation/permutation-invariant fingerprint of a cluster and its two tet rings.
    // Congruent neighbourhoods (e.g. repeated sharp-edge wedge segments) fail identically.
    auto shapeSignature = [&](const std::vector<int>& cluster) -> uint64_t {
        auto physicalTet = [&](int t) {
            return t >= 0 && t < static_cast<int>(Elems.size()) && !isDelEle(t) &&
                !isvirtualtet(t) && !ishulltet(t);
        };
        std::set<int> tets;
        for (int t : cluster) if (physicalTet(t)) tets.insert(t);
        for (int ring = 0; ring < 2; ++ring) {
            const std::vector<int> cur(tets.begin(), tets.end());
            for (int t : cur)
                for (int f = 0; f < 4; ++f) {
                    const int nb = getNeig(t, f);
                    if (physicalTet(nb)) tets.insert(nb);
                }
        }
        std::set<int> verts;
        for (int t : tets) for (int v : Elems[t].form) verts.insert(v);
        if (verts.empty()) return 0;
        double origin[3] = {DBL_MAX, DBL_MAX, DBL_MAX};
        for (int v : verts) {
            const double* p = Nodes[v].pt;
            if (p[0] < origin[0] || (p[0] == origin[0] && (p[1] < origin[1] ||
                (p[1] == origin[1] && p[2] < origin[2])))) {
                origin[0] = p[0]; origin[1] = p[1]; origin[2] = p[2];
            }
        }
        std::vector<std::array<long long, 4>> pts;
        for (int v : verts) {
            std::array<long long, 4> k;
            for (int a = 0; a < 3; ++a) k[a] = std::llround((Nodes[v].pt[a] - origin[a]) * 1e6);
            k[3] = isbndpnt(v) ? 1 : 0;
            pts.push_back(k);
        }
        std::sort(pts.begin(), pts.end());
        uint64_t h = 1469598103934665603ULL;
        h = (h ^ static_cast<uint64_t>(cluster.size())) * 1099511628211ULL;
        for (const auto& k : pts)
            for (int a = 0; a < 4; ++a)
                h = (h ^ static_cast<uint64_t>(k[a])) * 1099511628211ULL;
        return h;
    };

    auto collectBadClusters = [&]() {
        std::vector<int> badTets;
        std::unordered_set<int> badSet;
        for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
            if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
            if (!exceedsSkewnessLimit(Elems[t].q)) continue;
            if (isGeometricallyLocked(t)) continue;
            badTets.push_back(t);
            badSet.insert(t);
        }
        std::stable_sort(badTets.begin(), badTets.end(), [&](int a, int b) {
            return Elems[a].q < Elems[b].q;
        });
        std::unordered_set<int> visited;
        std::vector<std::vector<int>> clusters;
        for (int seed : badTets) {
            if (visited.count(seed)) continue;
            std::vector<int> comp(1, seed);
            visited.insert(seed);
            for (size_t head = 0; head < comp.size(); ++head) {
                const int t = comp[head];
                for (int f = 0; f < 4; ++f) {
                    const int nb = getNeig(t, f);
                    if (badSet.count(nb) && !visited.count(nb) && Elems[nb].geo == Elems[seed].geo) {
                        visited.insert(nb);
                        comp.push_back(nb);
                    }
                }
            }
            if (comp.size() <= 8) {
                clusters.push_back(std::move(comp));
            } else {
                // Partition large connected bad components into compact local blocks (up to 8 tets)
                // to avoid redundant overlapping patches.
                std::stable_sort(comp.begin(), comp.end(), [&](int a, int b) {
                    return Elems[a].q < Elems[b].q;
                });
                std::unordered_set<int> remaining(comp.begin(), comp.end());
                constexpr size_t maxBlock = 8;
                for (int cseed : comp) {
                    if (!remaining.count(cseed)) continue;
                    std::vector<int> block(1, cseed);
                    remaining.erase(cseed);
                    for (size_t head = 0; head < block.size() && block.size() < maxBlock; ++head) {
                        const int cur = block[head];
                        for (int f = 0; f < 4 && block.size() < maxBlock; ++f) {
                            const int nb = getNeig(cur, f);
                            if (!remaining.count(nb)) continue;
                            block.push_back(nb);
                            remaining.erase(nb);
                        }
                    }
                    clusters.push_back(std::move(block));
                }
            }
        }
        return clusters;
    };

    // Ultra-lightweight global homogenization (optlevel 99 only):
    // 1-2 sweeps of CSR Ideal-Apex (equilateral-target) smoothing + 1 fast depth-0 bulk flip sweep
    // to bring bulk/average Skewness down to Fluent-class levels (~0.28) in < 1s.
    auto runFastGlobalHomogenization = [&]() {
        const auto hStart = getTime_now();
        // Fast inline equilateral volume skewness (exact orient3d fallback on near-flat tets).
        auto fastSkewQ = [&](double* a, double* b, double* c, double* d) -> double {
            const double ab0 = b[0] - a[0], ab1 = b[1] - a[1], ab2 = b[2] - a[2];
            const double ac0 = c[0] - a[0], ac1 = c[1] - a[1], ac2 = c[2] - a[2];
            const double ad0 = d[0] - a[0], ad1 = d[1] - a[1], ad2 = d[2] - a[2];
            const double cx0 = ab1 * ac2 - ab2 * ac1, cx1 = ab2 * ac0 - ab0 * ac2, cx2 = ab0 * ac1 - ab1 * ac0;
            const double cy0 = ad1 * ab2 - ad2 * ab1, cy1 = ad2 * ab0 - ad0 * ab2, cy2 = ad0 * ab1 - ad1 * ab0;
            const double cz0 = ac1 * ad2 - ac2 * ad1, cz1 = ac2 * ad0 - ac0 * ad2, cz2 = ac0 * ad1 - ac1 * ad0;
            // Signed volume * 6 matching orient3d(a, b, d, c) == dot(ab, cross(ac, ad)).
            const double v6 = ab0 * cz0 + ab1 * cz1 + ab2 * cz2;
            const double ab2n = ab0 * ab0 + ab1 * ab1 + ab2 * ab2;
            const double ac2n = ac0 * ac0 + ac1 * ac1 + ac2 * ac2;
            const double ad2n = ad0 * ad0 + ad1 * ad1 + ad2 * ad2;
            const double bc0 = c[0] - b[0], bc1 = c[1] - b[1], bc2 = c[2] - b[2];
            const double bd0 = d[0] - b[0], bd1 = d[1] - b[1], bd2 = d[2] - b[2];
            const double cd0 = d[0] - c[0], cd1 = d[1] - c[1], cd2 = d[2] - c[2];
            const double maxE2 = std::max({ab2n, ac2n, ad2n,
                bc0 * bc0 + bc1 * bc1 + bc2 * bc2,
                bd0 * bd0 + bd1 * bd1 + bd2 * bd2,
                cd0 * cd0 + cd1 * cd1 + cd2 * cd2});
            if (!(maxE2 > 0.0) || !std::isfinite(v6)) return 0.0;
            if (v6 <= 0.0 || v6 * v6 <= 1e-12 * maxE2 * maxE2 * maxE2) {
                const double exactVol = GEOM_FUNC::orient3d(a, b, d, c);
                if (!(exactVol > std::max(0.0, minVolume_bw))) return 0.0;
                return volumeSkewQuality(a, b, c, d);
            }
            const double nx = ad2n * cx0 + ac2n * cy0 + ab2n * cz0;
            const double ny = ad2n * cx1 + ac2n * cy1 + ab2n * cz1;
            const double nz = ad2n * cx2 + ac2n * cy2 + ab2n * cz2;
            const double inv2v = 0.5 / v6;
            const double r2 = std::max((nx * nx + ny * ny + nz * nz) * (inv2v * inv2v), 0.25 * maxE2);
            if (!(r2 > 0.0) || !std::isfinite(r2)) return 0.0;
            constexpr double kReg = 0.32475952641916450533; // 3*sqrt(3)/16
            const double q = kReg * v6 / (r2 * std::sqrt(r2));
            return std::isfinite(q) ? std::max(0.0, std::min(1.0, q)) : 0.0;
        };

        std::vector<uint8_t> fixedNode(Nodes.size(), 0);
        for (int n = 0; n < static_cast<int>(Nodes.size()); ++n) {
            if (n == ghost || isDelNod(n) || isbndpnt(n) || lockV.count(n) || periodic_P.count(n))
                fixedNode[n] = 1;
        }
        {
            const auto end = BndTri.end();
            for (auto face = BndTri.begin(); face != end; face = BndTri.next(face)) {
                for (int v : {face.n1, face.n2, face.n3})
                    if (v >= 0 && v < static_cast<int>(fixedNode.size())) fixedNode[v] = 1;
            }
        }

        struct StarFace {
            int tet;
            double ax, ay, az;
            double bx, by, bz;
            double cx, cy, cz;
            double maxFaceE2;
            // Precomputed constant face normal cross product (b-a) x (c-a) oriented so
            // dot(nf, v - a) > 0 equals orient3d(a, b, c, v) > 0 (i.e. +6*signed_vol).
            double nfx, nfy, nfz;
        };

        std::vector<int> starOff, starCur, starTets;
        std::vector<StarFace> starFaces;
        std::vector<double> trialQ;

        bool starBuilt = false;
        std::vector<int> tailVerts;
        auto runIdealApexSweep = [&](double omegaPrimary, double minQCutoff = 1.0,
                                     const std::vector<int>* activeList = nullptr,
                                     std::vector<int>* recordBelowList = nullptr,
                                     double recordBelowCutoff = 0.0) -> int {
            const int nNodes = static_cast<int>(Nodes.size());
            const int nElems = static_cast<int>(Elems.size());
            if (!starBuilt) {
                starOff.assign(nNodes + 1, 0);
                for (int t = 0; t < nElems; ++t) {
                    if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
                    for (int j = 0; j < 4; ++j) {
                        const int v = Elems[t].form[j];
                        if (v >= 0 && v < nNodes && !fixedNode[v]) ++starOff[v + 1];
                    }
                }
                for (int v = 0; v < nNodes; ++v) starOff[v + 1] += starOff[v];
                starTets.resize(starOff[nNodes]);
                starCur = starOff;
                for (int t = 0; t < nElems; ++t) {
                    if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
                    for (int j = 0; j < 4; ++j) {
                        const int v = Elems[t].form[j];
                        if (v >= 0 && v < nNodes && !fixedNode[v]) starTets[starCur[v]++] = t;
                    }
                }
                starBuilt = true;
            }
            if (recordBelowList) recordBelowList->clear();

            int moved = 0;
            constexpr double kApexHeight = 1.2408064788027995; // sqrt(8 / (3*sqrt(3)))
            constexpr double kReg = 0.32475952641916450533;    // 3*sqrt(3)/16
            const int iterCount = activeList ? static_cast<int>(activeList->size()) : nNodes;
            for (int iter = 0; iter < iterCount; ++iter) {
                const int v = activeList ? (*activeList)[iter] : iter;
                if (fixedNode[v]) continue;
                const int beg = starOff[v], end = starOff[v + 1];
                const int deg = end - beg;
                if (deg < 4) continue;

                double oldMinQ = 1.0, oldSumQ = 0.0;
                for (int idx = beg; idx < end; ++idx) {
                    const double q = Elems[starTets[idx]].q;
                    if (q < oldMinQ) oldMinQ = q;
                    oldSumQ += q;
                }
                if (oldMinQ >= minQCutoff) continue;

                const double vx = Nodes[v].pt[0], vy = Nodes[v].pt[1], vz = Nodes[v].pt[2];
                double tx = 0.0, ty = 0.0, tz = 0.0;
                int validFaces = 0;
                starFaces.clear();
                starFaces.reserve(deg);

                for (int idx = beg; idx < end; ++idx) {
                    const int t = starTets[idx];
                    const int* fm = Elems[t].form;
                    int fIdx = -1;
                    for (int j = 0; j < 4; ++j) if (fm[j] == v) { fIdx = j; break; }
                    if (fIdx < 0) continue;
                    int ia, ib, ic, id;
                    DNC(fIdx, ia, ib, ic, id);
                    const double* pa = Nodes[fm[ib]].pt;
                    const double* pb = Nodes[fm[ic]].pt;
                    const double* pc = Nodes[fm[id]].pt;
                    const double ux = pb[0] - pa[0], uy = pb[1] - pa[1], uz = pb[2] - pa[2];
                    const double wx = pc[0] - pa[0], wy = pc[1] - pa[1], wz = pc[2] - pa[2];
                    const double ex = pc[0] - pb[0], ey = pc[1] - pb[1], ez = pc[2] - pb[2];
                    double nx = uy * wz - uz * wy, ny = uz * wx - ux * wz, nz = ux * wy - uy * wx;
                    const double nLen2 = nx * nx + ny * ny + nz * nz;
                    if (!(nLen2 > 1e-48)) continue;
                    const double nLen = std::sqrt(nLen2);
                    if (nx * (vx - pa[0]) + ny * (vy - pa[1]) + nz * (vz - pa[2]) < 0.0) {
                        nx = -nx; ny = -ny; nz = -nz;
                    }
                    const double h = kApexHeight * std::sqrt(0.5 * nLen) / nLen;
                    tx += (pa[0] + pb[0] + pc[0]) * (1.0 / 3.0) + nx * h;
                    ty += (pa[1] + pb[1] + pc[1]) * (1.0 / 3.0) + ny * h;
                    tz += (pa[2] + pb[2] + pc[2]) * (1.0 / 3.0) + nz * h;
                    ++validFaces;
                    const double maxF2 = std::max({ux * ux + uy * uy + uz * uz,
                        wx * wx + wy * wy + wz * wz, ex * ex + ey * ey + ez * ez});
                    starFaces.push_back(StarFace{t, pa[0], pa[1], pa[2], pb[0], pb[1], pb[2],
                        pc[0], pc[1], pc[2], maxF2, nx, ny, nz});
                }
                if (validFaces != deg) continue;
                const double invF = 1.0 / static_cast<double>(validFaces);
                tx *= invF; ty *= invF; tz *= invF;

                trialQ.resize(deg);
                const int nOmegas = oldMinQ < 0.25 ? 2 : 1;
                const double omegas[2] = {omegaPrimary, 0.5 * omegaPrimary};
                for (int oi = 0; oi < nOmegas; ++oi) {
                    const double px = vx + omegas[oi] * (tx - vx);
                    const double py = vy + omegas[oi] * (ty - vy);
                    const double pz = vz + omegas[oi] * (tz - vz);
                    double newMinQ = 1.0, newSumQ = 0.0;
                    bool ok = true;
                    for (int k = 0; k < deg; ++k) {
                        const StarFace& sf = starFaces[k];
                        const double pa0 = sf.ax - px, pa1 = sf.ay - py, pa2 = sf.az - pz;
                        const double pb0 = sf.bx - px, pb1 = sf.by - py, pb2 = sf.bz - pz;
                        const double pc0 = sf.cx - px, pc1 = sf.cy - py, pc2 = sf.cz - pz;
                        // v6 = dot(nf, p - a) = -dot(nf, a - p)
                        const double v6 = -(sf.nfx * pa0 + sf.nfy * pa1 + sf.nfz * pa2);
                        const double pa2n = pa0 * pa0 + pa1 * pa1 + pa2 * pa2;
                        const double pb2n = pb0 * pb0 + pb1 * pb1 + pb2 * pb2;
                        const double pc2n = pc0 * pc0 + pc1 * pc1 + pc2 * pc2;
                        const double maxE2 = std::max({sf.maxFaceE2, pa2n, pb2n, pc2n});
                        double q = 0.0;
                        if (v6 <= 0.0 || v6 * v6 <= 1e-12 * maxE2 * maxE2 * maxE2) {
                            double orig[3] = {Nodes[v].pt[0], Nodes[v].pt[1], Nodes[v].pt[2]};
                            Nodes[v].pt[0] = px; Nodes[v].pt[1] = py; Nodes[v].pt[2] = pz;
                            const int* fm = Elems[sf.tet].form;
                            const double exactVol = GEOM_FUNC::orient3d(
                                Nodes[fm[0]].pt, Nodes[fm[1]].pt, Nodes[fm[3]].pt, Nodes[fm[2]].pt);
                            q = (exactVol > std::max(0.0, minVolume_bw))
                                ? volumeSkewQuality(Nodes[fm[0]].pt, Nodes[fm[1]].pt, Nodes[fm[2]].pt, Nodes[fm[3]].pt)
                                : 0.0;
                            Nodes[v].pt[0] = orig[0]; Nodes[v].pt[1] = orig[1]; Nodes[v].pt[2] = orig[2];
                            if (!(q > 0.0)) { ok = false; break; }
                        } else {
                            // Circumcenter relative to p: (|pc|^2 (pa x pb) + |pb|^2 (pc x pa) + |pa|^2 (pb x pc)) / (2*v6)
                            const double cx0 = pa1 * pb2 - pa2 * pb1, cx1 = pa2 * pb0 - pa0 * pb2, cx2 = pa0 * pb1 - pa1 * pb0;
                            const double cy0 = pc1 * pa2 - pc2 * pa1, cy1 = pc2 * pa0 - pc0 * pa2, cy2 = pc0 * pa1 - pc1 * pa0;
                            const double cz0 = pb1 * pc2 - pb2 * pc1, cz1 = pb2 * pc0 - pb0 * pc2, cz2 = pb0 * pc1 - pb1 * pc0;
                            const double nx = pc2n * cx0 + pb2n * cy0 + pa2n * cz0;
                            const double ny = pc2n * cx1 + pb2n * cy1 + pa2n * cz1;
                            const double nz = pc2n * cx2 + pb2n * cy2 + pa2n * cz2;
                            const double inv2v = 0.5 / v6;
                            const double r2 = std::max((nx * nx + ny * ny + nz * nz) * (inv2v * inv2v), 0.25 * maxE2);
                            q = kReg * v6 / (r2 * std::sqrt(r2));
                            if (q > 1.0) q = 1.0;
                            if (!(q > 0.0) || !std::isfinite(q)) { ok = false; break; }
                        }
                        trialQ[k] = q;
                        if (q < newMinQ) newMinQ = q;
                        newSumQ += q;
                    }
                    if (!ok) continue;
                    const bool better = (newMinQ > oldMinQ + 1e-7) ||
                        (newMinQ >= oldMinQ - 1e-12 && newSumQ > oldSumQ + 1e-6 * deg) ||
                        (oldMinQ > 0.25 && newMinQ > 0.22 && newSumQ > oldSumQ + 1e-4 * deg);
                    if (better) {
                        Nodes[v].pt[0] = px; Nodes[v].pt[1] = py; Nodes[v].pt[2] = pz;
                        for (int k = 0; k < deg; ++k) Elems[starFaces[k].tet].q = trialQ[k];
                        oldMinQ = newMinQ;
                        ++moved;
                        break;
                    }
                }
                if (recordBelowList && oldMinQ < recordBelowCutoff) recordBelowList->push_back(v);
            }
            return moved;
        };

        // Sweep 1: Fast depth-0 bulk flips (2-3 / 3-2 / 4-4) on tets with Skewness > 0.65
        // FIRST, so valence-3 flat slivers are eliminated before smoothing.
        const int savedDepth = optflipdeep;
        optflipdeep = 0;
        int bulkFlips = 0;
        const int nElems = static_cast<int>(Elems.size());
        for (int t = 0; t < nElems; ++t) {
            if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
            if (Elems[t].q >= 0.35) continue; // Skewness <= 0.65
            int cur = t;
            if (removebadtet(cur, -1) > 0) ++bulkFlips;
        }
        optflipdeep = savedDepth;
        const auto t1 = getTime_now();

        // Sweep 2: Full cached Ideal-Apex smoothing pass across all interior vertices,
        // recording stars that still have Skewness > 0.60 (q < 0.40) for targeted polish.
        const int moved1 = runIdealApexSweep(0.80, 1.0, nullptr, &tailVerts, 0.40);
        const auto t2 = getTime_now();

        // Sweep 3: Sparse targeted polish only over recorded tail vertices (reusing CSR table).
        const int moved2 = runIdealApexSweep(0.75, 0.40, &tailVerts);
        if (infolevel > 0) {
            const auto t3 = getTime_now();
            meshLogger->info("Volume Skewness fast homogenization: flips={}({:.3f}s) smooth1={}({:.3f}s) smooth2={}({:.3f}s) total={:.3f}s",
                bulkFlips, getTime(hStart, t1), moved1, getTime(t1, t2), moved2, getTime(t2, t3), getTime(hStart, t3));
        }
    };

    const auto passStart = getTime_now();
    prepareQuality(0);
    SkewQuality bestQuality = measureSkewQuality();
    logRound(0, bestQuality, SkewRoundStats{}, getTime(passStart, getTime_now()));

    std::unordered_set<uint64_t> failedLocalSignatures;
    std::unordered_set<uint64_t> failedTetSignatures;
    auto tetLocalSignature = [&](int t) -> uint64_t {
        uint64_t h = 14695981039346656037ULL;
        auto mix = [&](uint64_t v) { h ^= v; h *= 1099511628211ULL; };
        std::array<int, 4> k{{Elems[t].form[0], Elems[t].form[1], Elems[t].form[2], Elems[t].form[3]}};
        std::sort(k.begin(), k.end());
        std::set<int> verts(k.begin(), k.end());
        for (int v : k) mix(static_cast<uint64_t>(v + 1));
        for (int f = 0; f < 4; ++f) {
            const int nb = getNeig(t, f);
            if (nb >= 0 && nb < static_cast<int>(Elems.size()) && !isDelEle(nb) &&
                !isvirtualtet(nb) && !ishulltet(nb)) {
                for (int nv : Elems[nb].form) verts.insert(nv);
            }
        }
        for (int v : verts) {
            mix(static_cast<uint64_t>(v + 1));
            for (int axis = 0; axis < 3; ++axis) {
                uint64_t bits = 0;
                const double val = Nodes[v].pt[axis];
                std::memcpy(&bits, &val, sizeof(bits));
                mix(bits);
            }
        }
        return h;
    };

    if (args.optloop > 0) {
        runFastGlobalHomogenization();
        bestQuality = measureSkewQuality();
    }
    for (int loop = 0; loop < args.optloop && bestQuality.nBad > 0; ++loop) {
        const auto roundStart = getTime_now();
        skewStats = SkewRoundStats{};
        SkewMeshSnapshot saved;
        bool hasSnapshot = false;

        // Round 0 clears the bulk of bad cells with one global pass followed by fast
        // active-set flips/collapses/smoothing (no repeated full-mesh scans).
        if (loop == 0) {
            saved.capture(*this, bestQuality);
            hasSnapshot = true;
            const auto savedPointBudget = topologyInteriorPointBudget;
            topologyInteriorPointBudget = 0;
            TopologicalPass(improve_goal, 0, 1, true);
            SmoothPass(1, improve_goal);
            topologyInteriorPointBudget = savedPointBudget;
            runActiveBadCleanup(3, 5);
        }

        // Single-tier local combined optimization (maxRings = 2) with cluster + per-tet skip caches.
        const auto clusters = collectBadClusters();
        for (const auto& cluster : clusters) {
            std::vector<int> liveCluster;
            std::vector<uint64_t> badTetSigs;
            bool anyFreshBad = false;
            for (int t : cluster) {
                if (t >= 0 && t < static_cast<int>(Elems.size()) && !isDelEle(t) &&
                    !isvirtualtet(t) && !ishulltet(t)) {
                    liveCluster.push_back(t);
                    if (exceedsSkewnessLimit(Elems[t].q)) {
                        const uint64_t ts = tetLocalSignature(t);
                        badTetSigs.push_back(ts);
                        if (!failedTetSignatures.count(ts)) anyFreshBad = true;
                    }
                }
            }
            if (badTetSigs.empty() || !anyFreshBad) continue;
            const uint64_t sig = clusterSignature(liveCluster);
            const uint64_t ssig = shapeSignature(liveCluster);
            if (failedLocalSignatures.count(sig) || failedLocalSignatures.count(ssig)) continue;
            if (!hasSnapshot) {
                saved.capture(*this, bestQuality);
                hasSnapshot = true;
            }
            if (!optimizeSkewLocalCluster(liveCluster, true, true, 2)) {
                failedLocalSignatures.insert(sig);
                failedLocalSignatures.insert(ssig);
                for (uint64_t ts : badTetSigs) failedTetSignatures.insert(ts);
            }
        }

        if (loop > 0 && skewStats.localOptAccepted == 0) {
            logRound(loop + 1, bestQuality, skewStats, getTime(roundStart, getTime_now()));
            break;
        }

        // Propagate local improvements outward strictly on the active bad set.
        runActiveBadCleanup(2, 1);
        const SkewQuality current = measureSkewQuality();
        const double elapsed = getTime(roundStart, getTime_now());
        const bool tailRegressed = (loop >= 1 && current.nExtreme >= bestQuality.nExtreme &&
            current.n95 > bestQuality.n95 && current.excessEnergy > bestQuality.excessEnergy);
        const bool improved = !tailRegressed && isBetterSkewQuality(bestQuality, current);
        const bool extremeDropped = current.nExtreme < bestQuality.nExtreme;
        const bool n95Dropped = current.n95 < bestQuality.n95;
        const bool worstDropped = current.worst < bestQuality.worst - 1e-3;
        const size_t badDrop = bestQuality.nBad > current.nBad ? (bestQuality.nBad - current.nBad) : 0;
        const size_t minUsefulDrop = bestQuality.nBad > 100
            ? std::max<size_t>(4, bestQuality.nBad / 15)
            : 1;
        const bool usefulProgress = extremeDropped || worstDropped || n95Dropped ||
            (badDrop >= minUsefulDrop && current.n95 <= bestQuality.n95);
        if (improved) bestQuality = current;
        else if (hasSnapshot) saved.restoreTo(*this, true);
        logRound(loop + 1, bestQuality, skewStats, elapsed);
        if (!improved) break;
        if (loop >= 1 && !usefulProgress) break;
    }
    if (bestQuality.nBad && infolevel > 0)
        meshLogger->warn("Volume Skewness target unmet: {} cells above {}", bestQuality.nBad, improve_goal);
    return 1;
}

int DT::TraditionalOptPass(Args& args) {
	int nbad = 0;
	double improve_goal = 1, minD = 0, minAvgD = 0, maxD = 0, maxAvgD = 0, minq;
	int nLoop = args.optloop;

	improve_Metric = SUS_METRIC;
	improve_goal = prepareQuality(args.optTh);
	printQuality(improve_goal, nbad, minq, false);
	minVolume_bw = 1e-16;

	for (int loop = 0; loop < nLoop; loop++) {
		if (infolevel > 0)
			meshLogger->info("Loop {}:", loop);

		if (args.constrain == 0) {
			updateminVolume();
			improve_step = false;
			flipEdgPass(1);
			improve_step = true;
		}
        else if (infolevel > 0) meshLogger->info("Flip bndEdg: {}/{}", 0, 0);

		improve_goal = prepareQuality(args.optTh);
		TopologicalPass(improve_goal, args.optanglestrict, 1);
		if (args.optlevel > 1) SmoothPass(1, improve_goal);
		printQuality(improve_goal, nbad, minq, false);

		if (nbad == 0) break;
	}

    if (args.optlevel > 1 && !modifyBnd && AniSol.empty() &&
        repairFixedBoundaryTets(args.optanglestrict)>0)
        printQuality(improve_goal,nbad,minq,false);
	printfDihedral(minD, minAvgD, maxD, maxAvgD);
	if (args.outworsttet)
		printQuality(improve_goal, nbad, minq, true);

	return 1;
}

int DT::OptbyAnisotropicPass(Args& args) {
	int nbad = 0, splitcontract_old = INT_MAX;
	double improve_goal = 1, minD = 0, minAvgD = 0, maxD = 0, maxAvgD = 0, minq;
	optflipdeep = 0;
	improve_Metric = 5;//Anisotropic quality check
	improve_goal = 0.0288675;
	int nLoop = args.optloop;
	minVolume_bw = 1e-16;

	for (int loop = 0; loop < nLoop; loop++) {
		if (infolevel > 0) meshLogger->info("Loop {}:", loop);

		int splitcontract = sizeControlPass(0.65, 1.3);

		improve_Metric = 5;//Anisotropic quality check
		improve_goal = 0.0288675;
		prepareQuality();

		TopologicalPass(improve_goal, args.optanglestrict, 1);

		SmoothPass(1, 1);

		improve_Metric = 3;//Volume
		improve_goal = 1e-12;
		prepareQuality();
		for (int loop0 = 0; loop0 < 2; loop0++) {
			TopologicalPass(improve_goal, args.optanglestrict, 1);
			SmoothPass(1, improve_goal);
			printQuality(improve_goal, nbad, minq, false);
			if (nbad == 0) break;
		}
	}

	improve_Metric = 3;//Volume
	improve_goal = 1e-10;
	prepareQuality();
	for (int loop = 0; loop < 2; loop++) {
		TopologicalPass(improve_goal, args.optanglestrict, 1);
		SmoothPass(1, improve_goal);
		printQuality(improve_goal, nbad, minq, false);
		if (nbad == 0) break;
	}

	improve_Metric = 2;//
	improve_goal = std::sin(ANGLE2RADIO(1e-2));
	prepareQuality();
	for (int loop = 0; loop < 2; loop++) { 
		TopologicalPass(improve_goal, args.optanglestrict, 1);
		SmoothPass(1, improve_goal);
		printQuality(improve_goal, nbad, minq, false);
		if (nbad == 0) break;
	}

	return 1;
}

int DT::OrthogonalityOptPass(Args& args) {
	int nLoop = args.optloop;
    int nbad=0;
    double minq;
	improve_Metric = 8; //Orthogonality
	double improve_goal = prepareQuality(args.optTh);
	printQuality(0.01, nbad, minq, false);

	for (int loop = 0; loop < nLoop; loop++) {
		improve_goal = prepareQuality(args.optTh);
		TopologicalPass(improve_goal, args.optanglestrict, 1);
		SmoothPass(1, improve_goal);
		printQuality(0.01, nbad, minq, false);
	}
    if (args.optanglestrict > 0) {
        repairOrthogonalTail(args.optanglestrict, nLoop);
        printQuality(0.01, nbad, minq, false);
    }
	return 1;
}

int DT::prepareBoundarySmoothPoint(int n, BoundarySmoothWorkspace& workspace) {
    if (!modifyBnd) return 0;
    auto& star = workspace.star;
    auto& neighbors = workspace.neighbors;
    auto& points = workspace.points;
    auto& faces = workspace.faces;
    if (n < 0 || n >= static_cast<int>(Nodes.size()) || isDelNod(n) || n == ghost ||
        !isbndpnt(n) || isCornerpnt(n) || lockV.count(n))
        return 0;
    findSphere(n, star);
    star.erase(std::remove_if(star.begin(), star.end(),
                              [&](int t) { return isDelEle(t) || ishulltet(t) || isvirtualtet(t); }),
               star.end());
    neighbors.clear();
    points.clear();
    faces.clear();
    std::array<double, 3> normal = {{0, 0, 0}};
    double len = 0, scale = 0;
    bool locked = false;
    double minimum = DBL_MAX, oldSum = 0;
    for (int t : star) {
        minimum = std::min(minimum, Elems[t].q);
        oldSum += Elems[t].q;
        for (int p : Elems[t].form) {
            if (p == n || !isbndpnt(p)) continue;
            int *e = BndEdg.find(n, p);
            if (!e) continue;
            if (lockE.count(*e)) locked = true;
            if (isSegmentpnt(n) && SurEdgs[*e].constrain <= 0) continue;
            if (std::find(neighbors.begin(), neighbors.end(), p) == neighbors.end())
                neighbors.push_back(p);
        }
        for (int j = 0; j < 4; ++j) {
            if (Elems[t].form[j] == n) continue;
            std::array<int, 3> f;
            int k = 0;
            for (int a = 0; a < 4; ++a)
                if (a != j) f[k++] = Elems[t].form[a];
            int *index = BndTri.find(f[0], f[1], f[2]);
            if (!index) continue;
            if (lockF.count(*index)) locked = true;
            faces.push_back(f);
            for (int p : f) {
                points.push_back(p);
                scale = std::max(scale, distance(Nodes[p].pt, Nodes[n].pt));
            }
            if (len == 0) {
                double *a = Nodes[f[0]].pt;
                double *b = Nodes[f[1]].pt;
                double *c = Nodes[f[2]].pt;
                for (int x = 0; x < 3; ++x) {
                    int y = (x + 1) % 3, z = (x + 2) % 3;
                    normal[x] = (b[y] - a[y]) * (c[z] - a[z]) - (b[z] - a[z]) * (c[y] - a[y]);
                }
                len = std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]);
            }
        }
    }
    if (locked || neighbors.empty() || !(minimum > 0) || !(scale > 0)) return 0;
    // Move only on an existing plane or straight feature segment.
    if (isFacetpnt(n)) {
        if (!(len > 0)) return 0;
        bool planar = true;
        for (int p : points) {
            double dot = 0;
            for (int k = 0; k < 3; ++k)
                dot += normal[k] * (Nodes[p].pt[k] - Nodes[n].pt[k]);
            if (std::abs(dot) > 1e-10 * len * scale) {
                planar = false;
                break;
            }
        }
        if (!planar) return 0;
    } else if (isSegmentpnt(n)) {
        if (neighbors.size() != 2) return 0;
        Eigen::Vector3d v = Eigen::Map<Eigen::Vector3d>(Nodes[neighbors[0]].pt) -
                            Eigen::Map<Eigen::Vector3d>(Nodes[n].pt);
        Eigen::Vector3d w = Eigen::Map<Eigen::Vector3d>(Nodes[neighbors[1]].pt) -
                            Eigen::Map<Eigen::Vector3d>(Nodes[n].pt);
        if (v.cross(w).norm() > 1e-10 * scale * scale || v.dot(w) >= 0) return 0;
        // A straight feature may still border a curved triangle fan. Its
        // motion must stay in every incident surface plane, not just the line.
        bool tangent = true;
        const Eigen::Vector3d axis = v - w;
        for (const auto& f : faces) {
            const Eigen::Vector3d a(Nodes[f[0]].pt), b(Nodes[f[1]].pt), c(Nodes[f[2]].pt);
            const Eigen::Vector3d faceNormal = (b - a).cross(c - a);
            if (!(faceNormal.squaredNorm() > 0) ||
                std::abs(faceNormal.dot(axis)) > 1e-10 * faceNormal.norm() * axis.norm()) {
                tangent = false;
                break;
            }
        }
        if (!tangent) return 0;
    } else return 0;
    workspace.normal = normal;
    workspace.normalLength = len;
    workspace.scale = scale;
    workspace.minimum = minimum;
    workspace.qualitySum = oldSum;
    return 1;
}

int DT::smoothPlanarBoundaryPoint(int n, double floor, BoundarySmoothWorkspace& workspace) {
    if (periodic_P.count(n) || !prepareBoundarySmoothPoint(n, workspace)) return 0;
    auto& star = workspace.star;
    auto& neighbors = workspace.neighbors;
    auto& faces = workspace.faces;
    auto& qualities = workspace.qualities;
    const auto& normal = workspace.normal;
    const double len = workspace.normalLength, scale = workspace.scale;
    const double minimum = workspace.minimum, oldSum = workspace.qualitySum;
    const int count = static_cast<int>(star.size());
    const auto originalQuality = optimizationPolicy.enabled ? measureOptimizationQuality(*this, &star) : OptimizationQuality{};
    double direction[3];
    {
        // Central differences of mean quality, projected to the permitted tangent.
        Eigen::Vector3d gradient = Eigen::Vector3d::Zero();
        const double h = scale * 1e-5;
        for (int axis = 0; axis < 3; ++axis) {
            double values[2] = {0, 0};
            for (int side = 0; side < 2; ++side) {
                double pos[3];
                for (int k = 0; k < 3; ++k)
                    pos[k] = Nodes[n].pt[k];
                pos[axis] += (side ? 1 : -1) * h;
                for (int t : star) {
                    double *v[4];
                    for (int k = 0; k < 4; ++k)
                        v[k] = Elems[t].form[k] == n ? pos : Nodes[Elems[t].form[k]].pt;
                    values[side] += tetquality(v[0], v[1], v[2], v[3], nullptr, improve_Metric);
                }
            }
            gradient[axis] = (values[1] - values[0]) / (2 * h);
        }
        if (isFacetpnt(n)) {
            Eigen::Vector3d axis(normal.data());
            axis /= len;
            gradient -= axis * gradient.dot(axis);
        } else {
            Eigen::Vector3d axis = Eigen::Map<Eigen::Vector3d>(Nodes[neighbors[0]].pt) -
                                   Eigen::Map<Eigen::Vector3d>(Nodes[neighbors[1]].pt);
            axis.normalize();
            gradient = axis * gradient.dot(axis);
        }
        if (!gradient.allFinite() || !(gradient.norm() > 0)) return 0;
        gradient *= scale * .25 / gradient.norm();
        for (int k = 0; k < 3; ++k)
            direction[k] = gradient[k];
    }
    qualities.resize(star.size());
    // Protect the poor tail while allowing good cells to trade quality.
    const double cutoff = std::min(minimum, 0.1);
    double alpha = 1;
    for (int trial = 0; trial < 10; ++trial, alpha *= .5) {
        double position[3];
        for (int k = 0; k < 3; ++k)
            position[k] = Nodes[n].pt[k] + alpha * direction[k];
        bool valid = true;
        OptimizationQuality candidateQuality;
        double sum = 0;
        for (size_t j = 0; j < star.size(); ++j) {
            int t = star[j];
            double *v[4];
            for (int k = 0; k < 4; ++k)
                v[k] = Elems[t].form[k] == n ? position : Nodes[Elems[t].form[k]].pt;
            double q = tetquality(v[0], v[1], v[2], v[3], nullptr, improve_Metric);
            if (!(q >= cutoff) || !(quality_sus(v[0], v[1], v[2], v[3]) >= floor)) {
                valid = false;
                break;
            }
            if (optimizationPolicy.enabled) addOptimizationQuality(*this, candidateQuality, v[0], v[1], v[2], v[3]);
            qualities[j] = q;
            sum += q;
        }
        if (!valid || !(sum > oldSum + 1e-12 * count)) continue;
        if (optimizationPolicy.enabled && !optimizationPointAccept(optimizationPolicy, originalQuality, candidateQuality)) continue;
        // Positive volume alone does not exclude a folded boundary triangle.
        for (auto f : faces) {
            Eigen::Vector3d a(Nodes[f[0]].pt), b(Nodes[f[1]].pt), c(Nodes[f[2]].pt);
            Eigen::Vector3d before = (b - a).cross(c - a);
            if (!pointOnBoundaryPlane(a.data(), b.data(), c.data(), position)) {
                valid = false; break;
            }
            if (f[0] == n) a = Eigen::Map<Eigen::Vector3d>(position);
            if (f[1] == n) b = Eigen::Map<Eigen::Vector3d>(position);
            if (f[2] == n) c = Eigen::Map<Eigen::Vector3d>(position);
            if (!(before.dot((b - a).cross(c - a)) > 0)) {
                valid = false;
                break;
            }
        }
        if (!valid) continue;
        for (int k = 0; k < 3; ++k)
            Nodes[n].pt[k] = position[k];
        for (size_t j = 0; j < star.size(); ++j) {
            int t = star[j];
            Elems[t].q = qualities[j];
        }
        return 1;
    }
    return 0;
}

namespace {
// Treat periodic links as an undirected graph: corners can have more than one
// partner, and a full translation orbit must move as one unit.
std::vector<std::vector<int>> periodicSmoothGroups(const DT& mesh) {
    std::map<int, std::vector<int>> graph;
    for (const auto& entry : mesh.periodic_P) for (int partner : entry.second) {
        graph[entry.first].push_back(partner);
        graph[partner].push_back(entry.first);
    }
    std::set<int> visited;
    std::vector<std::vector<int>> groups;
    for (const auto& entry : graph) {
        if (!visited.insert(entry.first).second) continue;
        std::vector<int> group(1, entry.first);
        for (size_t i = 0; i < group.size(); ++i)
            for (int partner : graph[group[i]])
                if (visited.insert(partner).second) group.push_back(partner);
        std::sort(group.begin(), group.end());
        if (group.size() > 1) groups.push_back(group);
    }
    return groups;
}
}

int DT::smoothPeriodicBoundaryGroup(const std::vector<int>& group, double floor) {
    if (!modifyBnd || group.size() < 2 ||
        (improve_Metric != SUS_METRIC && improve_Metric != 2)) return 0;
    // Called only between parallel color sweeps. Validate every member before
    // evaluating any trial, and commit all coordinates/caches together.
    std::vector<BoundarySmoothWorkspace> work(group.size());
    std::vector<std::array<double, 3>> origins(group.size()), positions(group.size());
    std::map<int, size_t> member;
    std::map<int, double> cellCutoffs;
    std::set<std::array<int, 3>> faces;
    std::vector<Eigen::Vector3d> normals;
    double scale = DBL_MAX;
    auto constrain = [&](Eigen::Vector3d normal) {
        const double length = normal.norm();
        if (!(length > 0)) return;
        normal /= length;
        for (const auto& basis : normals) normal -= basis * normal.dot(basis);
        if (normal.norm() > 1e-10 && normals.size() < 3) normals.push_back(normal.normalized());
    };
    for (size_t i = 0; i < group.size(); ++i) {
        const int n = group[i];
        if (!prepareBoundarySmoothPoint(n, work[i])) return 0;
        member[n] = i;
        std::copy(Nodes[n].pt, Nodes[n].pt + 3, origins[i].begin());
        scale = std::min(scale, work[i].scale);
        for (int t : work[i].star)
            cellCutoffs[t] = std::max(cellCutoffs[t], std::min(work[i].minimum, 0.1));
        for (auto face : work[i].faces) {
            const Eigen::Vector3d a(Nodes[face[0]].pt), b(Nodes[face[1]].pt), c(Nodes[face[2]].pt);
            constrain((b - a).cross(c - a));
            std::sort(face.begin(), face.end());
            faces.insert(face);
        }
        if (isSegmentpnt(n)) {
            const Eigen::Vector3d axis =
                (Eigen::Vector3d(Nodes[work[i].neighbors[0]].pt) -
                 Eigen::Vector3d(Nodes[work[i].neighbors[1]].pt)).normalized();
            const Eigen::Vector3d normal = axis.unitOrthogonal();
            constrain(normal);
            constrain(axis.cross(normal));
        }
    }
    if (normals.size() == 3 || !(scale > 0) || !std::isfinite(scale)) return 0;
    std::vector<int> cells;
    std::vector<double> cutoffs, qualities;
    std::map<int, size_t> cellIndex;
    double oldSum = 0;
    for (const auto& entry : cellCutoffs) {
        cellIndex[entry.first] = cells.size();
        cells.push_back(entry.first);
        cutoffs.push_back(entry.second);
        oldSum += Elems[entry.first].q;
    }
    std::vector<OptimizationQuality> originalSides;
    if (optimizationPolicy.enabled) for (const auto& w : work)
        originalSides.push_back(measureOptimizationQuality(*this, &w.star));
    qualities.resize(cells.size());
    auto place = [&](const Eigen::Vector3d& delta) {
        for (size_t i = 0; i < group.size(); ++i)
            for (int k = 0; k < 3; ++k) positions[i][k] = origins[i][k] + delta[k];
    };
    auto point = [&](int n) -> double* {
        const auto it = member.find(n);
        return it == member.end() ? Nodes[n].pt : positions[it->second].data();
    };
    auto evaluate = [&](bool validate, double& sum) {
        sum = 0;
        for (size_t i = 0; i < cells.size(); ++i) {
            const int* f = Elems[cells[i]].form;
            double *a = point(f[0]), *b = point(f[1]), *c = point(f[2]), *d = point(f[3]);
            const double q = tetquality(a, b, c, d, nullptr, improve_Metric);
            if (!std::isfinite(q)) return false;
            if (validate && (!(GEOM_FUNC::orient3d(a, b, c, d) < 0) ||
                !(q >= cutoffs[i]) || !(quality_sus(a, b, c, d) >= floor))) return false;
            qualities[i] = q;
            sum += q;
        }
        return std::isfinite(sum);
    };
    Eigen::Vector3d gradient = Eigen::Vector3d::Zero();
    const double h = scale * 1e-5;
    for (int axis = 0; axis < 3; ++axis) {
        double values[2];
        for (int side = 0; side < 2; ++side) {
            Eigen::Vector3d delta = Eigen::Vector3d::Zero();
            delta[axis] = (side ? 1 : -1) * h;
            place(delta);
            if (!evaluate(false, values[side])) return 0;
        }
        gradient[axis] = (values[1] - values[0]) / (2 * h);
    }
    for (const auto& normal : normals) gradient -= normal * gradient.dot(normal);
    if (!gradient.allFinite() || !(gradient.norm() > 0)) return 0;
    gradient *= scale * 0.25 / gradient.norm();
    double alpha = 1;
    for (int trial = 0; trial < 10; ++trial, alpha *= 0.5) {
        place(alpha * gradient);
        double sum;
        if (!evaluate(true, sum) || !(sum > oldSum + 1e-12 * cells.size())) continue;
        bool valid = true;
        // A gain on one periodic side must not hide a loss on another side.
        for (const auto& w : work) {
            double sideSum = 0;
            for (int t : w.star) sideSum += qualities[cellIndex[t]];
            if (sideSum < w.qualitySum - 1e-12 * w.star.size()) { valid = false; break; }
        }
        if (!valid) continue;
        if (optimizationPolicy.enabled) {
            for (size_t side = 0; side < work.size() && valid; ++side) {
                OptimizationQuality candidate;
                for (int t : work[side].star) {
                    const auto& v = Elems[t].form;
                    addOptimizationQuality(*this, candidate, point(v[0]), point(v[1]), point(v[2]), point(v[3]));
                }
                valid = optimizationPointAccept(optimizationPolicy, originalSides[side], candidate);
            }
            if (!valid) continue;
        }
        for (const auto& f : faces) {
            const Eigen::Vector3d a(Nodes[f[0]].pt), b(Nodes[f[1]].pt), c(Nodes[f[2]].pt);
            const Eigen::Vector3d nextA(point(f[0])), nextB(point(f[1])), nextC(point(f[2]));
            if (!pointOnBoundaryPlane(a.data(), b.data(), c.data(), nextA.data()) ||
                !pointOnBoundaryPlane(a.data(), b.data(), c.data(), nextB.data()) ||
                !pointOnBoundaryPlane(a.data(), b.data(), c.data(), nextC.data())) {
                valid = false; break;
            }
            if (!((b - a).cross(c - a).dot((nextB - nextA).cross(nextC - nextA)) > 0)) {
                valid = false; break;
            }
        }
        if (!valid) continue;
        for (size_t i = 0; i < group.size(); ++i)
            std::copy(positions[i].begin(), positions[i].end(), Nodes[group[i]].pt);
        for (size_t i = 0; i < cells.size(); ++i) Elems[cells[i]].q = qualities[i];
        return 1;
    }
    return 0;
}

int DT::QuicklyOptPass(Args& args) {
    if (infolevel > 0) meshLogger->info("QuicklyOptPass");
	int nLoop = args.optloop;
    optflipdeep = 0;
    if (optPlanarDegree > 0) {
        updateminVolume();
        refineHighDegreePlanarPoints(optPlanarDegree);
    }
    for (int loop = 0; loop < nLoop; ++loop) {
        updateminVolume();
        improve_step = false;
        flipEdgPass(1);
        improve_step = true;

        // Shape smoothing comes first. SUS retains its regularized shape
        // objective instead of trading average shape for a local angle gain.
        improve_Metric = SUS_METRIC;
        double improve_goal = prepareQuality(args.optTh);
        TopologicalPass(improve_goal, args.optanglestrict, 1);
		SmoothPass(1, improve_goal);
        int nbad = 0;
        double minq;
        printQuality(improve_goal, nbad, minq, false);
    }
    return 1;
}

int DT::OptSizeControl_yunbo(double lamasize, 
	std::unordered_map<int, double>& facetSize,
	std::unordered_map<int, int>& facetNum,
	std::unordered_map<int, double>& elementSize,
	std::unordered_map<int, int>& elementNum, Args& args) {
    // Refinement can undo a repair and create a different sliver. Keep the
    // established size trajectory, then enable the unified repair chain for
    // the protected final optimization and the remaining geometric failures.
    struct DeferredTopologyRepair {
        bool& deferred; bool saved;
        explicit DeferredTopologyRepair(bool& flag) : deferred(flag), saved(flag) { deferred = true; }
        void resume() { deferred = saved; }
        ~DeferredTopologyRepair() { deferred = saved; }
    } deferredRepair(topologyRepairDeferred);

	int nLoop = args.optloop;
    int nbad = 0;
    double minq;
    std::vector<int> nearTets;
	optflipdeep = 0;

    QuantityControl = true; // BW updates the live region counts during insertion.
    const auto needsSplit = [&](int geoID, double maxEdgLen) {
        if (lamasize > 0 && maxEdgLen > lamasize * 4.0 / 3.0) return true;
        const double size = elementSize[geoID];
        if (size > 0 && maxEdgLen > size) return true;
        const int count = elementNum[geoID];
        return count > 0 && GeoNum[geoID] < count;
    };

    if (infolevel > 1) {
        const std::map<int, double> regionSizes(elementSize.begin(), elementSize.end());
        for (const auto& target : regionSizes)
            meshLogger->debug("Size control region: GeoID={} size={}", target.first, target.second);
    }

    auto runRefinement = [&]() {
        MeshStageLog stageLog(*this, "Size-control refinement");
        int stop = 0;
        {
        // Refinement changes acceptance only within this scope.
        struct RestoreAcceptance {
            BWAcceptance& value;
            BWAcceptance saved;
            ~RestoreAcceptance() { value = saved; }
        } restoreAcceptance{bwAcceptance, bwAcceptance};
        bwAcceptance = BWAcceptance::VolumeOnly;
        improve_step = true;
		GeoNum.clear();
		for (int i = 0; i < Elems.size(); i++) {
			if (isDelEle(i) || ishulltet(i) || isvirtualtet(i))
				continue;
			GeoNum[Elems[i].geo]++;
		}

		FacetNum.clear();
		for (int i = 0; i < SurTris.size(); i++) {
			if (isDelSurTri(i))
				continue;
			int fid = SurTris[i].parent;
			FacetNum[fid]++;
		}


        const bool hasFacetTargets = !facetSize.empty() || !facetNum.empty();
        const auto facetNeedsSplit = [&](int edge, double length) {
            if (!hasFacetTargets) return false;
            for (int face : SurEdgs[edge].face) {
                const int fid = SurTris[face].parent;
                const auto size = facetSize.find(fid);
                const auto count = facetNum.find(fid);
                const bool countTarget = count != facetNum.end() && count->second > 0;
                if (countTarget && FacetNum[fid] >= count->second) continue;
                if (size != facetSize.end() && size->second > 0) {
                    if (length > size->second) return true;
                } else if (countTarget) return true;
            }
            return false;
        };

        // One live worklist for both kinds of edge. Only the changed cavity is
        // rescheduled; recycled element slots below the scan position are not lost.
        std::deque<int> pending;
        std::vector<unsigned char> queued(Elems.size(), 0);
        const auto enqueue = [&](int t) {
            if (isDelEle(t) || ishulltet(t) || isvirtualtet(t)) return;
            if (queued.size() <= static_cast<size_t>(t)) queued.resize(Elems.size(), 0);
            if (!queued[t]) { queued[t] = 1; pending.push_back(t); }
        };
        for (int t = 0; t < static_cast<int>(Elems.size()); ++t) enqueue(t);
        RefinementBoundaryEdges refinementBoundary(*this);
        int redirected = 0, boundarySplits = 0, interiorSplits = 0;
        while (!pending.empty()) {
            const int i = pending.front(); pending.pop_front(); queued[i] = 0;
            if (isDelEle(i) || ishulltet(i) || isvirtualtet(i)) continue;
            const int geoID = Elems[i].geo;
            double maxEdgLen = 0;
            int p1 = -1, p2 = -1, boundaryEdge = -1;
            for (int j = 0; j < 6; ++j) {
                const int a = Elems[i].form[Egid[j][0]], b = Elems[i].form[Egid[j][1]];
                const double length = distance(Nodes[a].pt, Nodes[b].pt);
                if (length <= maxEdgLen) continue;
                const int* entry = isbndpnt(a) && isbndpnt(b) ? BndEdg.find(a, b) : nullptr;
                const int edge = entry ? *entry : -1;
                if (edge >= 0 && refinementBoundary.protectedEdge(edge)) continue;
                if (!needsSplit(geoID, length) && !(edge >= 0 && facetNeedsSplit(edge, length))) continue;
                maxEdgLen = length; p1 = a; p2 = b; boundaryEdge = edge;
            }
            if (p1 < 0) continue;
            double addV[3];
            for (int k = 0; k < 3; ++k) addV[k] = .5 * (Nodes[p1].pt[k] + Nodes[p2].pt[k]);
            if (boundaryEdge < 0) {
                boundaryEdge = refinementBoundary.nearby(addV, maxEdgLen, geoID);
                if (boundaryEdge >= 0) {
                    ++redirected;
                    const double length = distance(Nodes[SurEdgs[boundaryEdge].iStart].pt,
                        Nodes[SurEdgs[boundaryEdge].iEnd].pt);
                    if (!needsSplit(geoID, length) && !facetNeedsSplit(boundaryEdge, length)) continue;
                }
            }
            if (boundaryEdge >= 0) {
                const int edge = longestRefinementBoundaryEdge(*this, boundaryEdge);
                if (edge < 0 || refinementBoundary.protectedEdge(edge)) continue;
                const int node = splitEdg(edge);
                if (node <= 0) continue;
                // A nested paired/periodic attempt can overwrite this workspace.
                // Rejected plans may contain unallocated (-1) element slots.
                const auto& plan = serialBW.plan;
                if (plan.status != BWStatus::Inserted || plan.request.node != node) {
                    findSphere(node, nearTets);
                    for (int t : nearTets) enqueue(t);
                }
                if (plan.status == BWStatus::Inserted) {
                    for (int t : plan.newElements) enqueue(t);
                }
                ++boundarySplits;
            } else {
                const int node = addNode(addV[0], addV[1], addV[2], .5 * (Nodes[p1].space + Nodes[p2].space));
                nearTets.assign(1, i);
                if (BW_insert_vertex(node, nearTets, 1, -1, {{p1, p2}}) != 1) {
                    DelNod(node);
                    continue;
                }
                for (int t : serialBW.plan.newElements) enqueue(t);
                ++interiorSplits;
            }
            ++stop;
            // Longest-boundary-edge propagation can operate outside this cell.
            enqueue(i);
        }
        if (infolevel > 1) meshLogger->info("Unified refinement: boundary={} interior={} redirected={}",
            boundarySplits, interiorSplits, redirected);

        }
        return stop;
    };

    auto runOptimization = [&]() {
        improve_step = true;
        updateminVolume();
        flipEdgPass(1);
        improve_Metric = SUS_METRIC;
        const double improve_goal = prepareQuality(args.optTh);
        TopologicalPass(improve_goal, args.optanglestrict, 1);
        SmoothPass(1, improve_goal);
        const int worstTet = printQuality(improve_goal, nbad, minq, false);
        return needsTopologyRepair(worstTet, args.optanglestrict, !topologyRepairDeferred);
    };

    // Bounded segment search performed best with optimization before refinement.
    for (int loop = 0; loop < nLoop; ++loop) {
        if (infolevel > 0) meshLogger->info("Size-control round {}/{}", loop + 1, nLoop);
        improve_step = true;
        const bool worstNeedsOptimization = runOptimization();
        const int stop = runRefinement();
		//outTempMesh("./temp"+std::to_string(loop) + ".vtk");
        // Finish small remaining size tasks locally instead of another global sweep.
        if (stop < 20 && !worstNeedsOptimization) break;
    }


    deferredRepair.resume();
    Args optimizationArgs = args;
    optimizationArgs.optloop = 4;
    optimizationArgs.optTh = 0.1;
    return QuicklyOptPass(optimizationArgs);
}

int DT::QuicklyOptCoarsePass(Args& args) {
	int nbad = 0;
	double improve_goal = 1, minD = 0, minAvgD = 0, maxD = 0, maxAvgD = 0, minq;
	improve_Metric = 1;
	improve_goal = SUS_METRIC;
	int nLoop = args.optloop;
	prepareQuality();
	for (int loop = 0; loop < nLoop; loop++) {
		printQuality(improve_goal, nbad, minq, false);
		//sizeControlPass(1e10, 1e10);
		improve_step = false;

		int contract1 = contractEdgPass(1e10);
		int contract2 = contshortEdgPass(1e10);

		flipEdgPass(1);

		improve_step = true;

		prepareQuality();
		TopologicalPass(improve_goal, args.optanglestrict, 1);
		SmoothPass(1, improve_goal);

		if (contract1 + contract2 < 100)
			break;
	}

	printQuality(improve_goal, nbad, minq, false);
	return 1;
}

int DT::VolumeImprovePass(Args& args) {
	//Volume uniformity
	meshLogger->debug("Volume uniformity");
	int nLoop = std::max(args.optloop, 100), ntet, fail = 0;
	double minV, maxV, Avg, Energy, Variance, oldminAvgD, max_minAvgD = 0;
	double minq = 0, minD = 0, minAvgD = 0, maxD = 0, maxAvgD = 0, improve_goal;
    // The stopping criterion needs angles even when diagnostic scans are disabled.
    const auto updateDihedral = [&]() {
        if (infolevel > 0) printfDihedral(minD, minAvgD, maxD, maxAvgD);
        else calculateDihedral(minD, minAvgD, maxD, maxAvgD);
    };

	int smooth_type = args.optlevel < 15 ? args.optlevel - 10 : 0;
	int Energy_tpye = 2;
	if (smooth_type == 0) Energy_tpye = 0;
	if (smooth_type == 1) Energy_tpye = 1;
	improve_Metric = 3;
	prepareQuality();
	meshLogger->debug("Initial:");
	if (infolevel >= 2) calGlobalEnergy(minV, maxV, ntet, Avg, Variance, Energy, Energy_tpye);
	updateDihedral();
	oldminAvgD = minAvgD;
	max_minAvgD = std::max(max_minAvgD, std::floor(minAvgD * (smooth_type == 0 ? 10.0 : 100.0)) / (smooth_type == 0 ? 10.0 : 100.0));
	for (int loop = 0; loop < nLoop; loop++) {
		meshLogger->info("Loop {}:", loop);
		//sizeControlPass(minEdge, maxEdge);
		improve_Metric = 1;
		improve_goal = 0.4;
		//improve_goal = std::sin(ANGLE2RADIO(40));
		prepareQuality();
		TopologicalPass(improve_goal, args.optanglestrict, 10);
		//printQuality(improve_goal, nbad, minq, false);
		//flipEdgPass(3);
		improve_Metric = 3;
		prepareQuality();
		SmoothPassForVolume(5, smooth_type);
		updateDihedral();
		if (infolevel >= 2) calGlobalEnergy(minV, maxV, ntet, Avg, Variance, Energy, Energy_tpye);
		//outTempMesh("./temp_" + std::to_string(loop) + ".vtk");
		if (std::floor(minAvgD * (smooth_type == 0 ? 10.0 : 100.0)) / (smooth_type == 0 ? 10.0 : 100.0) <= max_minAvgD) {
			fail++;
		}
		else {
			max_minAvgD = std::floor(minAvgD * (smooth_type == 0 ? 10.0 : 100.0)) / (smooth_type == 0 ? 10.0 : 100.0);
			fail = 0;
		}
		if (fail == 10)
			break;
	}
	if (args.optlevel == 15) {
		fail = 0;
		for (int loop = 0; loop < nLoop; loop++) {
			meshLogger->info("Loop {}", loop);
			//sizeControlPass(minEdge, maxEdge);
			improve_Metric = 1;
			//improve_goal = std::sin(ANGLE2RADIO(40));
			improve_goal = 0.4;
			prepareQuality();
			TopologicalPass(improve_goal, args.optanglestrict, 10);
			//flipEdgPass(3);
			improve_Metric = 3;
			prepareQuality();
			SmoothPassForVolume(5, 1);
			updateDihedral();
			if (infolevel >= 2) calGlobalEnergy(minV, maxV, ntet, Avg, Variance, Energy, 1);
			if (std::floor(minAvgD * 100.0) / 100.0 <= max_minAvgD) {
				fail++;
			}
			else {
				max_minAvgD = std::floor(minAvgD * 100.0) / 100.0;
				fail = 0;
			}
			if (fail == 10)
				break;
		}
	}
	return 0;
}

double DT::prepareQuality(double optTh) {
    if (!std::isfinite(optTh) || optTh < 0 || optTh > 1)
        throw std::invalid_argument("optTh must be a finite quality fraction in [0, 1]");
    MeshStageLog stageLog(*this, "Evaluate quality", 2);
    DTParallelScope parallelScope;
    const int workers = activeDTThreads(*this, 0, Elems.size());
#pragma omp parallel for num_threads(workers) schedule(static) if(workers > 1)
	for (int i = 0; i < Elems.size(); i++)
	{
		if (isDelEle(i) || isvirtualtet(i)  || (ghost != -1 && ishulltet(i)))
			continue;
		int a = Elems[i].form[0];
		int b = Elems[i].form[1];
		int c = Elems[i].form[2];
		int d = Elems[i].form[3];

		double q = 0;

		if (improve_Metric != 8) {
			double AniMetric[6] = { 0 };
			if (improve_Metric == 5) {
				getmm(a, b, c, d, AniMetric);
			}
            // A rejection witness is not the actual objective stored in q.
            q = tetquality(Nodes[a].pt, Nodes[b].pt, Nodes[c].pt, Nodes[d].pt,
                AniMetric, improve_Metric);
			if (q < 0) {
                meshLogger->warn("Warning:Inverted tet: {} {}", i, calVolume(i));
			}
		}
        else q = orthogonalQuality(i);

		Elems[i].q = q;
	}
    if (improve_Metric == VOLUME_SKEWNESS_METRIC) return skewnessLimit();
    // Rank physical cells only, using the just-refreshed active metric.
    // A fixed fraction would keep optimizing millions of already good cells
    // as the distribution improves. Cap its rank while retaining small-mesh behavior.
    // Non-finite values cannot participate in an ordered quality distribution.
    std::vector<double> qualities;
    qualities.reserve(Elems.size());
    for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
        if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
        if (std::isfinite(Elems[t].q)) qualities.push_back(Elems[t].q);
    }
    double improve_goal = -std::numeric_limits<double>::infinity();
    size_t count = 0;
    if (optTh > 0 && !qualities.empty()) {
        // Nearest rank: ceil(optTh * N). Avoid rounding an integral product
        // one ulp upwards into the next rank (for example, 0.07 * 100).
        const double target = std::nextafter(optTh * qualities.size(),
            -std::numeric_limits<double>::infinity());
        count = std::min(maxQualityCandidates, std::min(qualities.size(), std::max(size_t(1),
            static_cast<size_t>(std::ceil(target)))));
        const size_t rank = count - 1;
        std::nth_element(qualities.begin(), qualities.begin() + rank, qualities.end());
        // Topology uses <=, smoothing uses <. Include the selected rank and
        // all ties in both without changing either optimizer's interface.
        improve_goal = std::nextafter(qualities[rank],
            std::numeric_limits<double>::infinity());
    }
    if (infolevel > 1) meshLogger->debug(
        "Quality quantile: metric={} fraction={} goal={:.17g} cells={} target={} effective_fraction={:.6g}",
        improve_Metric, optTh, improve_goal, qualities.size(), count,
        qualities.empty() ? 0.0 : double(count) / qualities.size());
    return improve_goal;
}

int DT::printQuality(double  improve_goal, int& nbad, double& minq, bool outWorst) {
	// Quality drives stopping conditions at every verbosity level.
	int nElem = Elems.size(), nSum = 0, worstTet = -1;
	double SumQ = 0;
	minq = DBL_MAX;
	nbad = 0;

	for (int i = 0; i < nElem; i++) {
		if (isDelEle(i) || isvirtualtet(i) || ishulltet(i))
			continue;

		const double q = Elems[i].q;

		SumQ += q;
		nSum++;
		if (q < improve_goal)
			nbad++;

		if (q < minq) {
			minq = q;
			worstTet = i;
		}
	}

	if (infolevel > 0) {
		meshLogger->info("Quality : bad:{} minQ:{:3e} avg:{:.3e}", nbad, minq, nSum ? SumQ / nSum : 0.0);
	}

	return worstTet;
}

void DT::updateQuality(int i) {
	if (ishulltet(i) || isvirtualtet(i) || (ghost != -1 && ishulltet(i)))
		return;
	int a = Elems[i].form[0];
	int	b = Elems[i].form[1];
	int	c = Elems[i].form[2];
	int	d = Elems[i].form[3];
	double q = 0;
	if (improve_Metric != 8) {
		double AniMetric[6] = { 0 };
		if (improve_Metric == 5) {
			getmm(a, b, c, d, AniMetric);
		}
		q = tetquality(Nodes[a].pt, Nodes[b].pt, Nodes[c].pt, Nodes[d].pt, AniMetric, improve_Metric);
		//if (q < 0) {
		//	double ori = calVolume(i);
		//	meshLogger->warn("Warning:Inverted tet: {} {}", i, ori);
		//	q = tetquality(Nodes[a].pt, Nodes[b].pt, Nodes[c].pt, Nodes[d].pt, AniMetric, improve_Metric);
		//}
	}
    else {
        q=orthogonalQuality(i);
        // A cell-centre change also changes the shared-face term of neighbors.
        for(int face=0;face<4;++face) {
            const int neighbor=getNeig(i,face);
            if(neighbor>=0 && neighbor<static_cast<int>(Elems.size()) && !isDelEle(neighbor) &&
                !ishulltet(neighbor) && !isvirtualtet(neighbor))
                Elems[neighbor].q=orthogonalQuality(neighbor);
        }
    }

	Elems[i].q = q;
	return;
}

void DT::updateminVolume(void) {
    DTParallelScope parallelScope;
    const int workers = activeDTThreads(*this, 0, Elems.size());
    std::vector<double> minima(workers, 1e-10);
#pragma omp parallel num_threads(workers) if(workers > 1)
    {
        double localMin = 1e-10;
#pragma omp for schedule(static)
        for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
            if (isDelEle(t) || ishulltet(t) || isvirtualtet(t)) continue;
            localMin = std::min(calVolume(t), localMin);
        }
        minima[omp_get_thread_num()] = localMin;
    }
    minVolume_bw = *std::min_element(minima.begin(), minima.end());
}

// Smooth independent colors; retain every locally accepted point.
int DT::SmoothPass(int nloop, double improve_goal) {
    MeshStageLog stageLog(*this, "Smooth", 2);
    DTParallelScope parallelScope;
    susIdleStates.resize(Nodes.size());
    std::vector<std::vector<int>> colors;
    const auto periodicGroups = periodicSmoothGroups(*this);
    std::vector<unsigned char> periodicMembers(periodicGroups.empty() ? 0 : Nodes.size(), 0);
    for (const auto& group : periodicGroups) for (int n : group)
        if (n >= 0 && n < static_cast<int>(Nodes.size())) periodicMembers[n] = 1;
    long long success = 0, attempts = 0;
    long long periodicSuccess = 0, periodicAttempts = 0;
    for (int loop = 0; loop < nloop; ++loop) {
        // Accepted point moves are final. Only compute the floors needed by
        // their local guards; do not snapshot or re-evaluate the whole sweep.
        double minimumQualityFloor = 1e-12;
        const bool singleMetric=improve_Metric==2 || improve_Metric==6 || improve_Metric==VOLUME_SKEWNESS_METRIC;
        // Single-metric smoothing has no unrelated metric floors.
        if (!singleMetric && optimizationPolicy.enabled) {
            const auto quality = measureOptimizationQuality(*this);
            if (!quality.valid) return 0;
            optimizationPolicy.angleFloor = quality.minAngle;
            optimizationPolicy.jacobianFloor = quality.minJacobian;
        } else if (!singleMetric) {
            const int workers = activeDTThreads(*this, 0, Elems.size());
            std::vector<double> minima(workers, DBL_MAX);
#pragma omp parallel num_threads(workers) if(workers > 1)
            {
                double localMin = DBL_MAX;
#pragma omp for schedule(static)
                for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
                    if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
                    const auto& f = Elems[t].form;
                    localMin = std::min(localMin,
                        quality_sus(Nodes[f[0]].pt, Nodes[f[1]].pt, Nodes[f[2]].pt, Nodes[f[3]].pt));
                }
                minima[omp_get_thread_num()] = localMin;
            }
            minimumQualityFloor = *std::min_element(minima.begin(), minima.end());
        }
        colorBadQualityNodes(colors, improve_goal);
        // Also exclude value-only links; periodic groups own all their members.
        if (!periodicGroups.empty()) for (auto& color : colors)
            color.erase(std::remove_if(color.begin(), color.end(),
                [&](int n) { return periodicMembers[n] != 0; }), color.end());
        size_t maxGroup = 0;
        for (const auto& group : colors) maxGroup = std::max(maxGroup, group.size());
        const int workers = omp_in_parallel() ? 1 : static_cast<int>(
            std::max<size_t>(1, std::min<size_t>(std::max(1, std::min(128, num_threads)), maxGroup)));
        // One conflict graph covers boundary and interior nodes, including good
        // incident cells. Each color finishes before the next color starts.
#pragma omp parallel num_threads(workers) if(workers > 1) reduction(+:success, attempts)
        {
            BoundarySmoothWorkspace boundaryWorkspace;
            for (const auto& group : colors) {
#pragma omp for schedule(dynamic, 16)
                for (int i = 0; i < static_cast<int>(group.size()); ++i) {
                    const int node = group[i];
                    ++attempts;
                    success += (singleMetric
                        ? smoothWorstQualityPoints(std::vector<int>(1,node),improve_Metric,&boundaryWorkspace)
                        : improve_Metric == 8 ? smoothOrthogonalPoint(node,minimumQualityFloor,boundaryWorkspace)
                        : isbndpnt(node) ? smoothPlanarBoundaryPoint(node,minimumQualityFloor,boundaryWorkspace)
                                        : smoothInteriorPoint(node,minimumQualityFloor)) == 1;
                }
            }
        }
        // Serialize complete periodic orbits after ordinary workers finish:
        // paired stars may overlap each other or otherwise independent colors.
        if (!periodicGroups.empty() && modifyBnd &&
            (improve_Metric == SUS_METRIC || singleMetric)) {
            std::vector<unsigned char> candidate(Nodes.size(), 0);
            for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
                if (isDelEle(t) || isvirtualtet(t) || ishulltet(t)) continue;
                if (improve_Metric == VOLUME_SKEWNESS_METRIC ? !exceedsSkewnessLimit(Elems[t].q)
                    : !(improve_goal >= 1 || Elems[t].q < improve_goal)) continue;
                for (int n : Elems[t].form) candidate[n] = 1;
            }
            for (const auto& group : periodicGroups) {
                bool selected = false;
                for (int n : group)
                    if (n >= 0 && n < static_cast<int>(candidate.size()) && candidate[n]) selected = true;
                if (!selected) continue;
                ++periodicAttempts;
                periodicSuccess += (singleMetric ? smoothWorstQualityPoints(group,improve_Metric)
                    : smoothPeriodicBoundaryGroup(group,minimumQualityFloor)) == 1;
            }
        }
    }
    if (infolevel > 0) {
        meshLogger->info("Smooth: {}/{}", success, attempts);
        if (infolevel > 1 && !periodicGroups.empty())
            meshLogger->debug("Smooth periodic groups: {}/{}", periodicSuccess, periodicAttempts);
    }
    return 1;
}

//conbine laplace smooth and numerical smooth
int DT::smooth_ani(int iNod) {
	if (AniSol.size() == 0 || isbndpnt(iNod))
		return 0;
	double minq = DBL_MAX, sum_vol = 0, mm[6], vol, det, wcen[3] = { 0 }, d[3], newpos[3], alpha = 1;
	double* verts[4];
	std::vector<int> sph;
	std::vector<double> q;

	findSphere(iNod, sph);
	int n = sph.size();
	//get worse quality
	q.resize(n);

	//smooth by Anisotropic weighted centroid
	for (int i = 0; i < n; i++)
	{
		int ie = sph[i];
		int* form = Elems[ie].form;

		minq = std::min(minq, Elems[sph[i]].q);

		// Compute average metric (6 components)
		for (int j = 0; j < 6; j++) {
			mm[j] = 0.25 * (AniSol[form[0]][j] + AniSol[form[1]][j] + AniSol[form[2]][j] + AniSol[form[3]][j]);
		}

		vol = calVolume(ie);

		// Determinant of metric matrix
		det = mm[0] * (mm[3] * mm[5] - mm[4] * mm[4])
			- mm[1] * (mm[1] * mm[5] - mm[2] * mm[4])
			+ mm[2] * (mm[1] * mm[4] - mm[2] * mm[3]);

		if (det <= 1e-30)
			return 0.0;

		vol *= sqrt(det);

		sum_vol += vol;

		//get weighted centroid
		for (int m = 0; m < 3; m++)
			wcen[m] += 0.25 * vol * (Nodes[form[0]].pt[m] + Nodes[form[1]].pt[m] + Nodes[form[2]].pt[m] + Nodes[form[3]].pt[m]);
	}

	if (sum_vol <= 1e-30)
		return 0.0;

	for (int m = 0; m < 3; m++)
	{
		wcen[m] /= sum_vol;					//weighted
		d[m] = wcen[m] - Nodes[iNod].pt[m];				//displacement
		newpos[m] = Nodes[iNod].pt[m] + alpha * d[m];	//new position
	}

	bool moveflag = true;
	int iter = 0;
	while (iter < 6) {
		moveflag = true;
		for (int i = 0; i < n; i++)
		{
			for (int m = 0; m <= 3; m++)
			{
				int iElemNd = Elems[sph[i]].form[m];
				verts[m] = (iElemNd != iNod) ? Nodes[iElemNd].pt : newpos;
			}

			double AniMetric[6] = { 0 };
			getmm(Elems[sph[i]].form[0], Elems[sph[i]].form[1], Elems[sph[i]].form[2], Elems[sph[i]].form[3], AniMetric);

			q[i] = tetquality(verts[0], verts[1], verts[2], verts[3], AniMetric, improve_Metric);
			if (q[i] < minq) {
				moveflag = false;
				break; // This tet becomes invalid.
			}
		}
		if (moveflag) {
			break;
		}
		else {
			alpha /= 2.0;
			for (int j = 0; j < 3; j++) {
				newpos[j] = Nodes[iNod].pt[j] + alpha * d[j];
			}
			iter++;
		}
	} // while (iter < 3)
	if (moveflag) {
		//update qual
		for (int i = 0; i < n; i++)
			Elems[sph[i]].q = q[i];

		//update point position
		for (int j = 0; j < 3; j++)
			Nodes[iNod].pt[j] = newpos[j];

		return 1;
	}
	return 0;
}


DT::TopologyCandidate DT::topologyCandidate(int t) {
    TopologyCandidate candidate; candidate.tet = t;
    std::copy(Elems[t].form, Elems[t].form + 4, candidate.form.begin());
    return candidate;
}

bool DT::topologyCandidateCurrent(const TopologyCandidate& candidate) {
    const int t = candidate.tet;
    if (t < 0 || t >= static_cast<int>(Elems.size()) || isDelEle(t) ||
        isvirtualtet(t) || ishulltet(t)) return false;
    // Rolled-back flips can restore the same cell with a different vertex
    // order. Keep that candidate, but reject reused slots with other vertices.
    return std::equal(candidate.form.begin(), candidate.form.end(), Elems[t].form) ||
        std::is_permutation(candidate.form.begin(), candidate.form.end(), Elems[t].form);
}

bool DT::needsTopologyRepair(int t, double angleDegrees, bool includeJacobian) {
    if (t < 0 || t >= static_cast<int>(Elems.size()) ||
        isDelEle(t) || isvirtualtet(t) || ishulltet(t)) return false;
    const auto& p = Elems[t].form;
    if (includeJacobian) {
        const double jacobian = ScaledJacobian(Nodes[p[0]].pt, Nodes[p[1]].pt,
            Nodes[p[2]].pt, Nodes[p[3]].pt);
        if (!std::isfinite(jacobian) || jacobian < 1e-5) return true;
    }
    if (!(angleDegrees > 0)) return false;
    double minAngle = 0, maxAngle = 0;
    std::vector<double> angles;
    // CalDihedral expects the opposite orientation to DT's stored ordering.
    if (!CalDihedral(Nodes[p[0]].pt, Nodes[p[1]].pt, Nodes[p[3]].pt, Nodes[p[2]].pt,
        minAngle, maxAngle, angles, true)) return true;
    return !std::isfinite(minAngle) || RADIO2ANGLE(minAngle) < angleDegrees;
}

int DT::tryTopologyRepair(const TopologyCandidate& candidate, double insertionAngleDegrees, detail::QualityBudget* budget) {
    if (omp_in_parallel())
        throw std::logic_error("Topology repair must run outside a parallel region");
    if (!topologyRepairEnabled || !topologyCandidateCurrent(candidate)) return 0;
    // Size refinement keeps its existing angle-only insertion path.
    if (topologyRepairDeferred) {
        if (!needsTopologyRepair(candidate.tet, insertionAngleDegrees, false)) return 0;
        return removebadtet_addPnt(candidate.tet);
    }

    // Existing-vertex repairs follow the caller's active-quality selection.
    // The strict insertion angle must not suppress collapse, deeper flips,
    // or fixed-boundary local remeshing.

    int tet = candidate.tet;
    if (collapsePoorTetShortEdge(tet, insertionAngleDegrees, budget)) return 1;
    if (improve_Metric == 8) {
        // Orthogonal repairs need the real outside-neighbor stencil. Run deep
        // flips privately and validate the complete replacement before commit.
        if (remeshTopologyPatch(tet, budget)) return 1;
        if (!needsTopologyRepair(tet, insertionAngleDegrees)) return 0;
        return insertInteriorRepair(tet);
    }
    // Budget-checked proposals use a private constrained patch. No speculative deep
    // flip can mutate the host before its complete quality delta is accepted.
    if (budget) return remeshTopologyPatch(tet, budget);
    if (optflipdeep < 4) {
        struct RestoreFlipDepth {
            DT& mesh; int depth;
            explicit RestoreFlipDepth(DT& value) : mesh(value), depth(value.optflipdeep) {}
            ~RestoreFlipDepth() { mesh.optflipdeep = depth; }
        } restore(*this);
        optflipdeep = std::min(4, std::max(2, optflipdeep + 2));
        if (removebadtet(tet, -1) == 1) {
            if (infolevel > 1) meshLogger->debug("Topology repair: deeper flips succeeded");
            return 1;
        }
    }

    // Failed flips can relocate/reorder the seed. Do not repair a reused slot.
    if (tet < 0 || tet >= static_cast<int>(Elems.size()) || isDelEle(tet)) return 0;
    auto expected = candidate.form, actual = topologyCandidate(tet).form;
    std::sort(expected.begin(), expected.end());
    std::sort(actual.begin(), actual.end());
    if (actual != expected) return 0;

    // Each fallback validates its own actual cavity before committing changes.
    if (remeshTopologyPatch(tet)) {
        if (infolevel > 1) meshLogger->debug("Topology repair: remesh succeeded");
        return 1;
    }

    // Only operations that add vertices use the strict repair trigger.
    // Re-evaluate the live seed after all existing-vertex attempts; retain
    // the original tiny-Jacobian fallback as well as the requested angle.
    if (!needsTopologyRepair(tet, insertionAngleDegrees)) return 0;

    // Interior insertion cannot change a poor boundary triangle. Split its
    // longest edge first, including feature edges shared by multiple surfaces.
    // One split per frozen candidate bounds this fallback without recursively
    // refining the newly created children in the same call.
    if (modifyBnd && insertionAngleDegrees > 0) {
        int boundaryEdge = -1;
        double worstAngle = insertionAngleDegrees;
        const auto& points = Elems[tet].form;
        for (int opposite = 0; opposite < 4; ++opposite) {
            int face[3], next = 0;
            for (int k = 0; k < 4; ++k) if (k != opposite) face[next++] = points[k];
            const int* entry = BndTri.find(face[0], face[1], face[2]);
            if (!entry || isDelSurTri(*entry) || lockF.count(*entry)) continue;
            std::vector<double> angles;
            const double minimum = calculateTriangleAngles(Nodes[face[0]].pt,
                Nodes[face[1]].pt, Nodes[face[2]].pt, angles);
            if (!(minimum < worstAngle)) continue;
            if (AniSol.empty() && detail::boundaryQualityRefinementStagnates(*this,*entry,insertionAngleDegrees)) continue;
            int longest = -1;
            double maximum = -1;
            for (int k = 0; k < 3; ++k) {
                const int* edge = BndEdg.find(face[k], face[(k + 1) % 3]);
                if (!edge || isDelSurEdg(*edge)) continue;
                const double length = distance2(Nodes[face[k]].pt, Nodes[face[(k + 1) % 3]].pt);
                if (length > maximum) { maximum = length; longest = *edge; }
            }
            if (longest < 0 || lockE.count(longest)) continue;
            bool locked = false;
            for (int f : SurEdgs[longest].face) locked |= lockF.count(f) != 0;
            if (locked) continue;
            worstAngle = minimum;
            boundaryEdge = longest;
        }
        // Compare the incident triangles before splitting: a short local
        // edge must not repeatedly refine a fan while a longer side remains.
        if (boundaryEdge >= 0 && AniSol.empty())
            boundaryEdge = longestAdjacentQualityBoundaryEdge(*this,boundaryEdge);
        if (boundaryEdge >= 0) {
            struct RestoreAcceptance {
                BWAcceptance& value; BWAcceptance saved;
                ~RestoreAcceptance() { value = saved; }
            } restore{bwAcceptance, bwAcceptance};
            bwAcceptance = BWAcceptance::VolumeOnly;
            // splitEdg retains its positive/local-minimum volume floor and
            // maintains every incident surface, geometry ID and feature edge.
            struct PairScope {
                bool& active;
                explicit PairScope(bool& value) : active(value) { active = true; }
                ~PairScope() { active = false; }
            } pairing(qualityBoundarySplitInProgress);
            if (splitEdg(boundaryEdge) > 0) {
                if (infolevel > 1) meshLogger->debug("Topology repair: boundary split succeeded");
                return 1;
            }
        }
    }
    const int result = removebadtet_addPnt(tet);
    if (result == 1 && infolevel > 1) meshLogger->debug("Topology repair: insertion succeeded");
    return result;
}

int DT::TopologicalPass(double improve_goal, double repair_angle_degrees, int nloop, bool deferQualityRepairs) {
    MeshStageLog stageLog(*this, "Topology", 2);
    if (improve_Metric != VOLUME_SKEWNESS_METRIC)
        deferQualityRepairs = deferQualityRepairs && AniSol.empty() && topologyRepairEnabled && !topologyRepairDeferred;
    if (!std::isfinite(repair_angle_degrees) || repair_angle_degrees < 0 || repair_angle_degrees > 180)
        throw std::invalid_argument("Topology repair angle must be in [0, 180] degrees");
    size_t totalSuccess = 0, totalCandidates = 0;
    for (int loop = 0; loop < nloop; ++loop) {
        std::vector<TopologyCandidate> candidates;
        // Classify frozen cells in parallel, then gather in tet order to
        // preserve stable-sort ties and the serial sequence of mesh edits.
        std::vector<unsigned char> selected(Elems.size(), 0);
        const int workers = activeDTThreads(*this, 0, Elems.size());
#pragma omp parallel for num_threads(workers) if(workers > 1) schedule(static)
        for (int t = 0; t < static_cast<int>(Elems.size()); ++t) {
            if (isDelEle(t) || isvirtualtet(t) || ishulltet(t) || Elems[t].q < 0) continue;
            if (improve_Metric == VOLUME_SKEWNESS_METRIC) {
                selected[t] = exceedsSkewnessLimit(Elems[t].q);
                continue;
            }
            // Geometrically poor cells must not be hidden by a different
            // active objective or its cached threshold.
            if (Elems[t].q <= improve_goal || (improve_Metric != 8 && topologyRepairEnabled && !topologyRepairDeferred &&
                needsTopologyRepair(t, repair_angle_degrees)))
                selected[t] = 1;
        }
        for (int t = 0; t < static_cast<int>(selected.size()); ++t)
            if (selected[t]) candidates.push_back(topologyCandidate(t));
        std::stable_sort(candidates.begin(), candidates.end(),
            [&](const TopologyCandidate& a, const TopologyCandidate& b) {
                return Elems[a.tet].q < Elems[b.tet].q;
            });
        // Flips and immediate failure repairs follow the same candidate order
        // for every thread count. Smoothing and quality evaluation stay parallel.
        const int success = TopologicalPass_serial(candidates, improve_goal, repair_angle_degrees, deferQualityRepairs);
        totalSuccess += success;
        totalCandidates += candidates.size();
        if (success < 10) break;
    }
    if (infolevel > 0) meshLogger->info("Topology: {}/{}", totalSuccess, totalCandidates);
    if (infolevel > 1) meshLogger->info("Interior rescue: accepted={} searchRemaining={} smoothRemaining={} pointRemaining={} cellRemaining={} remeshRemaining={}", topologyInteriorRescued, topologyInteriorSearchBudget, topologyInteriorSmoothBudget, topologyInteriorPointBudget, topologyInteriorCellBudget, topologyRemeshTrialBudget);
    if (infolevel > 1) meshLogger->debug("Boundary region checks: old-pair={} missing-interface={} outer-conflict={} propagation-conflict={} unseeded={} interface-pair={} volume={} overlap-accepted={}",
        boundaryRegionChecks.oldPair,boundaryRegionChecks.missingFace,boundaryRegionChecks.outerConflict,
        boundaryRegionChecks.propagation,boundaryRegionChecks.unseeded,boundaryRegionChecks.interfacePair,
        boundaryRegionChecks.volume,boundaryRegionChecks.overlapAccepted);
    return 1;
}

int DT::TopologicalPass_serial(const std::vector<TopologyCandidate>& candidates,
    double improve_goal, double repair_angle_degrees, bool deferQualityRepairs) {
    MeshStageLog stageLog(*this, "Serial topology", 2);
    int success = 0;
    int insertionAttempts = 0, insertions = 0;
    for (auto candidate : candidates) {
        // Failed flips can restore the same physical tet in a different slot.
        if (improve_Metric == VOLUME_SKEWNESS_METRIC && !topologyCandidateCurrent(candidate)) {
            const int vertex = candidate.form[0];
            if (isDelNod(vertex)) continue;
            std::vector<int> star;
            findSphere(vertex,star);
            for (int cell : star) {
                candidate.tet = cell;
                if (topologyCandidateCurrent(candidate)) break;
            }
        }
        if (!topologyCandidateCurrent(candidate) || Elems[candidate.tet].q < 0 ||
            (improve_Metric == VOLUME_SKEWNESS_METRIC ? !exceedsSkewnessLimit(Elems[candidate.tet].q) :
             Elems[candidate.tet].q > improve_goal &&
             (improve_Metric == 8 || topologyRepairDeferred || !needsTopologyRepair(candidate.tet, repair_angle_degrees)))) continue;
        int t = candidate.tet;
        const int result = removebadtet(t, -1);
        if (result == 1) ++success;
        // A deferred caller may restrict repair to geometric emergencies.
        // Normal quality passes reach the full existing-vertex repair chain.
        else if (improve_Metric == VOLUME_SKEWNESS_METRIC) {
            if (t >= 0) candidate.tet = t;
            if (result == 0 && topologyCandidateCurrent(candidate) &&
                exceedsSkewnessLimit(Elems[candidate.tet].q)) {
                if (collapsePoorTetShortEdge(candidate.tet,0)) {
                    ++success;
                } else if (topologyInteriorPointBudget && topologyInteriorCellBudget) {
                    if (deferQualityRepairs) {
                        bool allBoundary = true;
                        for (int v : Elems[candidate.tet].form)
                            if (!isbndpnt(v)) allBoundary = false;
                        if (!allBoundary) continue;
                    }
                    ++insertionAttempts;
                    ++skewStats.insertAttempts;
                    const int inserted = insertInteriorRepair(candidate.tet);
                    insertions += inserted;
                    skewStats.insertSuccess += inserted;
                    success += inserted;
                }
            }
        }
        else if (improve_Metric != 8 && result == 0 && t >= 0 && !isDelEle(t) &&
            (!deferQualityRepairs || needsTopologyRepair(t, repair_angle_degrees)))
            success += tryTopologyRepair(topologyCandidate(t), repair_angle_degrees) == 1;
    }
    if (insertionAttempts && infolevel > 0)
        meshLogger->info("Interior insertions: {}/{}",insertions,insertionAttempts);
    return success;
}

// Pure flips: parallel calls use depth zero; serial calls retain optflipdeep.
int DT::removebadtet(int& iElm, int thread_n) {
	if (iElm < 0 || iElm >= static_cast<int>(Elems.size())) return 0;
	if (isDelEle(iElm))
		return 1;//remove success

	const int deepth = thread_n >= 0 ? 0 : (improve_step ? optflipdeep : 10);

	int p[4] = { Elems[iElm].form[0] ,Elems[iElm].form[1] ,Elems[iElm].form[2] ,Elems[iElm].form[3] };
	if (thread_n != -1) {
		for (int j = 0; j < 4; j++) {
			if (!tryOccupyNode(p[j], thread_n)) {
				for (int k = 0; k < j; k++)
					clearOccupyNode(p[k], thread_n);
				return -1;
			}
		}
	}

    struct SeedRelease {
        DT* mesh; const int* points; int owner;
        ~SeedRelease() {
            if (owner >= 0) for (int j = 0; j < 4; ++j)
                mesh->clearOccupyNode(points[j], owner);
        }
    } seedRelease{this, p, thread_n};

    // Reuse both ring buffers across this cell's edge attempts.
    detail::FlipWorkspaceLease flipBuffers;
    auto& wait_remove = flipBuffers.get().first;
    auto& shellPoints = flipBuffers.get().second;
    auto& boundaryCandidates = flipBuffers.get().third;

	for (int i = 0; i < 6; i++) {
		//find a edge not try
		int pa = Elems[iElm].form[Egid[i][0]];
		int pb = Elems[iElm].form[Egid[i][1]];
        if (isBndEdg(pa, pb)) {
            if (improve_step && thread_n < 0 && !omp_in_parallel() && topologyRepairEnabled &&
                !topologyRepairDeferred && modifyBnd && AniSol.empty() && improve_Metric != 8) {
                const int* edge=BndEdg.find(pa,pb);
                if(edge)boundaryCandidates.push_back(*edge);
            }
            continue;
        }
		wait_remove.assign(1, iElm);

		int ret = removeInteriorEdge(wait_remove, Egid[i][0], Egid[i][1], deepth, thread_n, shellPoints);

		if (ret == 1) {
			return 1;
		}

		// Recover only if the failed flip replaced or reordered the seed tet.
		if (isDelEle(iElm) || !std::equal(p, p + 4, Elems[iElm].form))
			iElm = findtet(p, wait_remove);
		if (iElm == -1) {
			return 0;
		}
	}

	for (int i = 0; i < 4; i++) {
		wait_remove.assign(1, iElm);

		int ret = removeface(wait_remove, i, deepth, thread_n);
		if (ret == 1) {
			return 1;//remove success
		}
		// Recover only if the failed flip replaced or reordered the seed tet.
		if (isDelEle(iElm) || !std::equal(p, p + 4, Elems[iElm].form))
			iElm = findtet(p, wait_remove);
		if (iElm == -1) {
			return 0;
		}
	}


    // Try the inexpensive interior flips first. Boundary replacement needs a
    // constrained local rebuild, and is reserved for the surviving poor seed.
    for(int edge:boundaryCandidates)
        if(tryBoundaryQualityFlip(edge))return 1;

	return 0;
}

int DT::removebadtet_addPnt(int iElm) {
    if (omp_in_parallel())
        throw std::logic_error("Topology insertion must run outside a parallel region");
    if (iElm < 0 || iElm >= static_cast<int>(Elems.size()) || isDelEle(iElm) ||
        isvirtualtet(iElm) || ishulltet(iElm)) return 0;
    if (topologyRepairEnabled && !topologyRepairDeferred && AniSol.empty())
        return insertInteriorRepair(iElm);
	int p0 = Elems[iElm].form[0];
	int p1 = Elems[iElm].form[1];
	int p2 = Elems[iElm].form[2];
	int p3 = Elems[iElm].form[3];

	double pnt[3] = { 0.0 }, space = 0;
	std::vector<int> shell, shellp;
	const auto interpolateCenterMetric = [&](int node, const int* vertices, size_t count) {
		if (AniSol.empty()) return;
		std::array<double, 6> metric{};
		for (size_t i = 0; i < count; ++i)
			for (int k = 0; k < 6; ++k) metric[k] += AniSol[vertices[i]][k];
		for (double& value : metric) value /= static_cast<double>(count);
		if (AniSol.size() <= static_cast<size_t>(node))
			AniSol.resize(std::max(AniSol.size() * 2, static_cast<size_t>(node + 1)));
		AniSol[node] = metric;
	};

	int nBndpnt = isbndpnt(p0) + isbndpnt(p1) + isbndpnt(p2) + isbndpnt(p3);
	int nBndedg = 0;

	if (nBndpnt >= 4) {
		for (int j = 0; j < 6; j++) {
			int pa = Elems[iElm].form[Egid[j][0]];
			int pb = Elems[iElm].form[Egid[j][1]];

			if (isBndEdg(pa, pb)) {
				nBndedg++;
			}
		}
		{
			double maxDis = 0;
			/******** Split Long Edge ********/
			std::vector<int> alltet, sph;
			for (int i = 0; i < 4; i++) {
				findSphere(Elems[iElm].form[i], sph);
				for (auto it : sph) {
					if (ishulltet(it) || isvirtualtet(it))
						continue;
					alltet.push_back(it);
				}
			}

			std::sort(alltet.begin(), alltet.end());
			alltet.erase(std::unique(alltet.begin(), alltet.end()), alltet.end());

			int tp1 = -1, tp2 = -1;
			for (auto it : alltet) {
				for (int j = 0; j < 6; j++) {
					int pa = Elems[it].form[Egid[j][0]];
					int pb = Elems[it].form[Egid[j][1]];

					double dis = distance(Nodes[pa].pt, Nodes[pb].pt);

                    if (!modifyBnd && BndEdg.find(pa, pb)) continue;

					if (dis > maxDis) {
						maxDis = dis;
						tp1 = pa;
						tp2 = pb;
					}
				}
			}

			if (tp1 != -1 && tp2 != -1) {
				if (auto* boundaryEntry = BndEdg.find(tp1, tp2)) {
					const int boundaryIndex = *boundaryEntry;
					int Edgid = boundaryIndex;
					int ret = splitEdg(Edgid);
				}
				else {
					int tempt = iElm;

					space = (Nodes[tp1].space + Nodes[tp2].space) * 0.5;
					for (int k = 0; k < 3; k++)
						pnt[k] = (Nodes[tp1].pt[k] + Nodes[tp2].pt[k]) * 0.5;

					int newp = addNode(pnt[0], pnt[1], pnt[2], space);

					tempt = iElm;
					int loc = locate_pnt(newp, tempt);
					if (loc < 1 || isvirtualtet(tempt) || ishulltet(tempt)) {//iNod is same point,and it's idx = -sameP
						DelNod(newp);
					}
					else {
						if (AniSol.size() > 0)
							Interpolate_met(tp1, tp2, newp, 0.5);

						shell.clear();
						shell.push_back(tempt);
						//B_W
						int ret = BW_insert_vertex(newp, shell, 1, -1, {{tp1, tp2}});
						if (ret == 1) {
							smoothInteriorPoint(newp);
						}
						else {
							DelNod(newp);
						}
					}
				}
			}
		}

		if (!isDelEle(iElm) && Elems[iElm].form[0] == p0 && Elems[iElm].form[1] == p1 && Elems[iElm].form[2] == p2 && Elems[iElm].form[3] == p3) {
			double len[6];
			int order[6] = { 0,1,2,3,4,5 };

			for (int j = 0; j < 6; j++) {
				int pa = Elems[iElm].form[Egid[j][0]];
				int pb = Elems[iElm].form[Egid[j][1]];
				len[j] = distance(Nodes[pa].pt, Nodes[pb].pt);
			}

			// sort index
			std::sort(order, order + 6, [&](int a, int b) {
				return len[a] > len[b];
				});

			for (int idx = 0; idx < 6; idx++) {
				if (isDelEle(iElm) || Elems[iElm].form[0] != p0 || Elems[iElm].form[1] != p1 || Elems[iElm].form[2] != p2 || Elems[iElm].form[3] != p3)
					break;

				int j = order[idx];
				int pa = Elems[iElm].form[Egid[j][0]];
				int pb = Elems[iElm].form[Egid[j][1]];

				if (auto* boundaryEntry = BndEdg.find(pa,pb)) {
					const int boundaryIndex = *boundaryEntry;
					if (modifyBnd) {
						int Edgid = boundaryIndex;
						int ret = splitEdgImpl(Edgid, 0, true);
					}
					continue;
				}

				for (int k = 0; k < 3; k++)
					pnt[k] = Nodes[pa].pt[k] + Nodes[pb].pt[k];

				space = Nodes[pa].space + Nodes[pb].space;

				if (nBndpnt == 4 && nBndedg == 5) {

					findShell(iElm, Egid[j][0], Egid[j][1], shell, shellp);

					for (int t = 0; t < shellp.size(); t++) {
						for (int k = 0; k < 3; k++)
							pnt[k] += Nodes[shellp[t]].pt[k];
						space += Nodes[shellp[t]].space;
					}

					space /= 1.0 * (shellp.size() + 2);
					for (int k = 0; k < 3; k++)
						pnt[k] /= 1.0 * (shellp.size() + 2);
				}
				else {
					space /= 2.0;
					for (int k = 0; k < 3; k++)
						pnt[k] /= 2.0;
				}

				int newp = addNode(pnt[0], pnt[1], pnt[2], space);
				if (!AniSol.empty()) {
					if (nBndedg == 5) {
						std::vector<int> vertices(shellp.begin(), shellp.end());
						vertices.push_back(pa);
						vertices.push_back(pb);
						interpolateCenterMetric(newp, vertices.data(), vertices.size());
					} else {
						Interpolate_met(pa, pb, newp, 0.5);
					}
				}

				int tempt = iElm;
				int loc = locate_pnt(newp, tempt);
				if (loc < 1 || isvirtualtet(tempt) || ishulltet(tempt)) {//iNod is same point,and it's idx = -sameP
					DelNod(newp);
				}
				else {
					shell.clear();
					shell.push_back(tempt);
					//B_W
					int ret = insertWithVolumeRetry(*this, newp, shell, 1,
                        minVolume_bw * topologyInsertionRetryVolumeRatio,
                        nBndpnt == 4 && nBndedg == 5 ? std::array<int, 2>{{-1, -1}} : std::array<int, 2>{{pa, pb}});
					if (ret == 1) {
						smoothInteriorPoint(newp);
					}
					else {
						DelNod(newp);
					}
				}
			}
		}
	
#if 0 // Temporarily disable level 3 (centroid insertion); retain levels 1 and 2.
		if (!isDelEle(iElm) && Elems[iElm].form[0] == p0 && Elems[iElm].form[1] == p1 && Elems[iElm].form[2] == p2 && Elems[iElm].form[3] == p3) {
			for (int k = 0; k < 3; k++)
				pnt[k] = (Nodes[p0].pt[k] + Nodes[p1].pt[k] + Nodes[p2].pt[k] + Nodes[p3].pt[k]) / 4.0;

			space = (Nodes[p0].space + Nodes[p1].space + Nodes[p2].space + Nodes[p3].space) / 4.0;

			int newp = addNode(pnt[0], pnt[1], pnt[2], space);
			const int vertices[4] = { p0, p1, p2, p3 };
			interpolateCenterMetric(newp, vertices, 4);

			int tempt = iElm;
			int loc = locate_pnt(newp, tempt);
			if (loc < 1 || isvirtualtet(tempt) || ishulltet(tempt) || tempt != iElm) {
				DelNod(newp);
			}
			else {
				shell.clear();
				shell.push_back(tempt);

				//B_W
				int ret = BW_insert_vertex(newp, shell, 1);
				if (ret == 1) {
					smoothInteriorPoint(newp);
				}
				else {
					DelNod(newp);
				}
			}
		}
#endif
	}
    else {
        return insertInteriorRepair(iElm);
    }

	if (isDelEle(iElm) || Elems[iElm].form[0] != p0 || Elems[iElm].form[1] != p1 || Elems[iElm].form[2] != p2 || Elems[iElm].form[3] != p3)
		return 1;

	return 0;
}

// Both insertion paths commit the final, validated serial plan.
int DT::commitInteriorInsertion() {
    BWPlan& plan = serialBW.plan;
    const size_t committedGrowth = plan.faces.size() > plan.cavity.size()
        ? plan.faces.size() - plan.cavity.size() : 0;
    std::vector<int>& slots = serialBW.slots;
    slots.clear(); slots.reserve(plan.faces.size());
    const int node = addNode(plan.request.point[0],plan.request.point[1],plan.request.point[2],plan.request.space);
    try {
        for (size_t i = 0; i < plan.faces.size(); ++i) slots.push_back(addElem());
    } catch (...) {
        for (int slot : slots) DelEle(slot);
        DelNod(node); throw;
    }
    commitBW(*this,plan,node,slots); finishBW(*this,plan);
    --topologyInteriorPointBudget; topologyInteriorCellBudget -= committedGrowth;
    return node;
}

// Standalone insertion at the exact circumcenter. The BW volume-only path
// enforces positive orientation and connectivity, without shape thresholds.
int DT::insertCircumcenter(int tet) {
    if (omp_in_parallel())
        throw std::logic_error("Circumcenter insertion must run outside a parallel region");
    if (!improve_step || !AniSol.empty() || !topologyInteriorPointBudget ||
        !topologyInteriorCellBudget || tet < 0 || tet >= static_cast<int>(Elems.size()) ||
        isDelEle(tet) || isvirtualtet(tet) || ishulltet(tet)) return 0;

    const auto& v = Elems[tet].form;
    BWRequest request;
    request.info = 1;
    request.trackAccess = false;
    request.acceptance = BWAcceptance::VolumeOnly;
    request.seeds.push_back(tet);
    request.initShell = initBWshell;
    if (!calCircum(Nodes[v[0]].pt,Nodes[v[1]].pt,Nodes[v[2]].pt,Nodes[v[3]].pt,
                   request.point.data(),nullptr)) return 0;
    for (double x : request.point) if (!std::isfinite(x)) return 0;
    for (int n : v) request.space += .25 * Nodes[n].space;

    BWPlan& plan = serialBW.plan;
    if (planBW(*this,request,plan) != BWStatus::Ready) return 0;
    // A remote circumcenter can locate a different cavity. Do not refine
    // unrelated cells or cross a constrained region boundary.
    if (std::find(plan.cavity.begin(),plan.cavity.end(),tet) == plan.cavity.end()) {
        if (infolevel > 1) meshLogger->debug("Circumcenter missed seed {}",tet);
        return 0;
    }
    const int region = Elems[tet].geo;
    for (int cell : plan.cavity)
        if (ishulltet(cell) || isvirtualtet(cell) || Elems[cell].geo != region) return 0;
    for (const BWFace& face : plan.faces)
        if (face.geo != region) return 0;
    if (plan.faces.size() > plan.cavity.size() + topologyInteriorCellBudget) return 0;
    commitInteriorInsertion();
    return 1;
}

// Preview a constrained BW cavity before allocating a node or committing cells.
// This path never splits boundary edges or moves existing boundary vertices.
int DT::insertInteriorRepair(int tet) {
    if (omp_in_parallel())
        throw std::logic_error("Interior repair must run outside a parallel region");
    if (!improve_step || !AniSol.empty() ||
        topologyInteriorPointBudget == 0 || topologyInteriorCellBudget == 0 ||
        tet < 0 || tet >= static_cast<int>(Elems.size()) ||
        isDelEle(tet) || isvirtualtet(tet) || ishulltet(tet)) return 0;
    const auto target = topologyCandidate(tet);
    std::array<int, 6> order = {{0,1,2,3,4,5}};
    std::array<double, 6> lengths;
    for (int e = 0; e < 6; ++e)
        lengths[e] = distance2(Nodes[target.form[Egid[e][0]]].pt, Nodes[target.form[Egid[e][1]]].pt);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        return lengths[a] == lengths[b] ? a < b : lengths[a] > lengths[b];
    });
    BWPlan& plan = serialBW.plan;
    int plansLeft=6, smoothLeft=2;
    int missedSeed=0;
    for (size_t attempt = 0; attempt <= order.size(); ++attempt) {
        const bool circumcenter = attempt == order.size();
        BWRequest request;
        request.info = 1; request.trackAccess = false;
        // Optimization insertion may temporarily lower shape/angle quality.
        // Geometry and a local volume floor govern this step instead.
        request.acceptance = BWAcceptance::VolumeOnly;
        request.seeds.push_back(tet); request.initShell = initBWshell;
        if (circumcenter) {
            // Last candidate: retain the exact circumcenter, after all edge
            // points and their existing local rescue attempts have failed.
            if (!calCircum(Nodes[target.form[0]].pt, Nodes[target.form[1]].pt,
                Nodes[target.form[2]].pt, Nodes[target.form[3]].pt,
                request.point.data(), nullptr)) continue;
            if (!std::isfinite(request.point[0]) || !std::isfinite(request.point[1]) ||
                !std::isfinite(request.point[2])) continue;
            for (int v : target.form) request.space += Nodes[v].space * 0.25;
            if (planBW(*this, request, plan) != BWStatus::Ready) continue;
        } else {
            const int edge = order[attempt];
            const int a = target.form[Egid[edge][0]], b = target.form[Egid[edge][1]];
            if (isBndEdg(a,b) || !(lengths[edge] > 0)) continue;
            request.midpointEdge = {{a, b}};
            request.space = (Nodes[a].space + Nodes[b].space) * 0.5;
            for (int k = 0; k < 3; ++k)
                request.point[k] = Nodes[a].pt[k] + (Nodes[b].pt[k] - Nodes[a].pt[k]) * 0.5;
            if (planBWOnEdge(*this, request, plan) != BWStatus::Ready &&
                !rescueInteriorPlan(plan,tet,plansLeft,smoothLeft,std::sqrt(lengths[order[0]]))) continue;
        }
        if (std::find(plan.cavity.begin(), plan.cavity.end(), tet) == plan.cavity.end()) {
            ++missedSeed;
            continue;
        }
        // Reject cross-region cavities and enforce the remaining growth budget.
        const int region = Elems[tet].geo;
        bool valid = true;
        for (int t : plan.cavity)
            if (isvirtualtet(t) || ishulltet(t) || Elems[t].geo != region) { valid = false; break; }
        for (const BWFace& face : plan.faces)
            if (face.geo != region) { valid = false; break; }
        if (!valid) continue;
        const size_t growth = plan.faces.size() > plan.cavity.size()
            ? plan.faces.size() - plan.cavity.size() : 0;
        if (growth > topologyInteriorCellBudget) continue;
        // Level 99 uses skewness to select seeds, never to veto insertion.
        // BW has already checked orientation and topology. Skip the relative
        // volume floor and all shape guards, including the circumcenter SUS test.
        if (improve_Metric == VOLUME_SKEWNESS_METRIC) {
            commitInteriorInsertion();
            return 1;
        }
        double oldMinVolume = DBL_MAX;
        for (int cell : plan.cavity) {
            const double volume = calVolume(cell);
            if (!std::isfinite(volume) || !(volume > 0)) { valid = false; break; }
            oldMinVolume = std::min(oldMinVolume, volume);
        }
        if (!valid || oldMinVolume == DBL_MAX) continue;
        // Match boundary-edge splitting: do not create cells more than one
        // order of magnitude smaller than the original cavity's smallest cell.
        const double volumeFloor = std::max(minVolume_bw, oldMinVolume * 0.1);
        for (const BWFace& face : plan.faces) {
            const double volume = GEOM_FUNC::orient3d(plan.request.point.data(),
                Nodes[face.vertices[0]].pt, Nodes[face.vertices[2]].pt,
                Nodes[face.vertices[1]].pt);
            if (!std::isfinite(volume) || !(volume > volumeFloor)) { valid = false; break; }
        }
        if (!valid && (circumcenter || !rescueInteriorPlan(plan,tet,plansLeft,smoothLeft,
            std::sqrt(lengths[order[0]])))) continue;
        if (improve_Metric == 8) {
            std::vector<std::array<int,4>> replacement;
            const int proposedNode = static_cast<int>(Nodes.size());
            for (const BWFace& face : plan.faces)
                replacement.push_back({{proposedNode,face.vertices[0],face.vertices[1],face.vertices[2]}});
            if (!acceptOrthogonalPatch(plan.cavity,replacement,proposedNode,plan.request.point.data())) continue;
        }
        if (circumcenter) {
            // Circumcenters can also subdivide a sliver into worse cells.
            // Accept this last attempt only when its actual cavity does not
            // lose minimum shape quality; the earlier insertion policy stays unchanged.
            double oldMinimum = DBL_MAX, newMinimum = DBL_MAX;
            for (int cell : plan.cavity) {
                const int* v = Elems[cell].form;
                oldMinimum = std::min(oldMinimum, quality_sus(Nodes[v[0]].pt,
                    Nodes[v[1]].pt, Nodes[v[2]].pt, Nodes[v[3]].pt));
            }
            for (const BWFace& face : plan.faces)
                newMinimum = std::min(newMinimum, quality_sus(plan.request.point.data(),
                    Nodes[face.vertices[0]].pt, Nodes[face.vertices[1]].pt, Nodes[face.vertices[2]].pt));
            if (!(newMinimum >= oldMinimum)) continue;
        }
        const int node = commitInteriorInsertion();
        if (circumcenter && infolevel > 1)
            meshLogger->debug("Interior circumcenter insertion succeeded: seed={} node={}", tet, node);
        // Leave quality recovery to subsequent topology/smoothing passes.
        return 1;
    }
    if (improve_Metric == VOLUME_SKEWNESS_METRIC && infolevel > 1)
        meshLogger->debug("Interior insertion failed: seed={} missedSeed={}",tet,missedSeed);
    return 0;
}

//find tet have p0,p1,p2,p3
int DT::findtet(int p[], std::vector<int> sph) {
	int i;
	for (i = 0; i < sph.size(); i++)
		if (isNod_in_Tet(p[0], sph[i]) != -1)
			if (isNod_in_Tet(p[1], sph[i]) != -1)
				if (isNod_in_Tet(p[2], sph[i]) != -1)
					if (isNod_in_Tet(p[3], sph[i]) != -1)
						return matchtet(p, sph[i]);
	findSphere(p[0], sph);
	for (i = 0; i < sph.size(); i++)
		if (isNod_in_Tet(p[0], sph[i]) != -1)
			if (isNod_in_Tet(p[1], sph[i]) != -1)
				if (isNod_in_Tet(p[2], sph[i]) != -1)
					if (isNod_in_Tet(p[3], sph[i]) != -1)
						return matchtet(p, sph[i]);
	return -1;
}

//Adjust the order of the 4 points of the tet
int DT::matchtet(int p[], int t) {
	// An unchanged ordering already has the required reciprocal face bonds.
	if (std::equal(p, p + 4, Elems[t].form)) return t;
	int oldp[4] = { 0 }, neig[4] = { 0 }, neigOrd[4] = { 0 };
	for (int i = 0; i < 4; i++) {
		if (Elems[t].form[i] == p[0]) { oldp[0] = i; }
		else if (Elems[t].form[i] == p[1]) { oldp[1] = i; }
		else if (Elems[t].form[i] == p[2]) { oldp[2] = i; }
		else if (Elems[t].form[i] == p[3]) { oldp[3] = i; }
		neig[i] = getNeig(t, i);
		neigOrd[i] = getNeigOrd(t, i);
	}
	for (int i = 0; i < 4; i++) {
		Elems[t].form[i] = p[i];
		bond(t, i, neig[oldp[i]], neigOrd[oldp[i]]);
	}
	return t;
}

int DT::SmoothPassForVolume(int nloop, int smooth_type) {
    MeshStageLog stageLog(*this, "Volume smooth", 2);
	std::vector<int> nodes;
	evalNodesToSmooth(nodes, 1);
    long long success = 0, attempts = 0;

	for (int loop = 0; loop < nloop; loop++) {
		//if constrain,there will change
		int iSuccess = 0;
		int iTried = 0;
		//Volume uniformity

		//Don't use openmp
		for (int i = 0; i < nodes.size(); ++i)
		{
			const int iNode = nodes[i];
			if (isbndpnt(iNode) || isDelNod(iNode) || iNode == ghost)
				continue;
			iTried++;
			if (smooth_type == 0) {//volume equal
				if (smooth_volume(iNode, false) == 1)
					iSuccess++;
			}
			else if (smooth_type == 1) {//angle equal
				if (smooth_volume(iNode, true) == 1)
					iSuccess++;
			}
			else if (smooth_type == 2) {//laplace
				if (smooth_diff(iNode, 0) == 1)
					iSuccess++;
			}
			else if (smooth_type == 3) {//weighted centre of gravity
				if (smooth_diff(iNode, 1) == 1)
					iSuccess++;
			}
			else if (smooth_type == 4) {//NODT,weighted external center
				if (smooth_diff(iNode, 2) == 1)
					iSuccess++;
			}
		}

        success += iSuccess;
        attempts += iTried;
	}
    if (infolevel > 0) meshLogger->info("Smooth: {}/{}", success, attempts);
	return 0;
}
/*
* Different smoothing methods
* type==0: laplace
* type==1: weighted centre of gravity
* type==2: NODT,weighted external center
*/
//Use with caution when having negative volumes
int DT::smooth_diff(int iNod, int type) {
	int i, m, iElem, iSecond;
	double newpos[3] = { 0 }, aimpos[3] = { 0 }, d[3] = { 0 }, alpha = 1;
	double* verts[4];
	std::vector<int> sph;
	std::unordered_map<int, bool> seen;
	std::vector<double> newVolume;

	findSphere(iNod, sph);
	int n = sph.size();
	newVolume.resize(n);
	for (i = 0; i < n; i++) {
		if (ishulltet(sph[i]))
			return 0;
	}

	if (type == 0) {
		//smooth by laplace
		for (i = 0; i < n; i++) {
			iElem = sph[i];
			for (m = 0; m < 4; m++) {
				iSecond = Elems[iElem].form[m];
				if (iSecond != iNod) {
					if (seen.find(iSecond) == seen.end()) {
						seen[iSecond] = true;
						aimpos[0] += Nodes[iSecond].pt[0];
						aimpos[1] += Nodes[iSecond].pt[1];
						aimpos[2] += Nodes[iSecond].pt[2];
					}
				}
			}
		}
		for (int m = 0; m < 3; m++) {
			aimpos[m] /= seen.size();
		}
	}
	else if (type == 1) {
		//CPT
		double volSum = 0;
		for (i = 0; i < n; i++) {
			iElem = sph[i];
			double vol = calVolume(iElem);
			volSum += vol;
			for (m = 0; m < 4; m++) {
				iSecond = Elems[iElem].form[m];
				aimpos[0] += Nodes[iSecond].pt[0] * vol;
				aimpos[1] += Nodes[iSecond].pt[1] * vol;
				aimpos[2] += Nodes[iSecond].pt[2] * vol;
			}
		}
		for (int m = 0; m < 3; m++) {
			aimpos[m] /= 4.0 * volSum;
		}
	}
	else if (type == 2) {
		//ODT
		double volSum = 0;
		for (i = 0; i < n; i++) {
			iElem = sph[i];
			double vol = calVolume(iElem);
			double cen[3] = { 0 }, rad = 0;
			volSum += vol;
			if (!calCircum(
				Nodes[Elems[iElem].form[0]].pt,
				Nodes[Elems[iElem].form[1]].pt,
				Nodes[Elems[iElem].form[2]].pt,
				Nodes[Elems[iElem].form[3]].pt, cen, &rad)) {
				//coplanar,can't calculate outer sphere
				return 0;
			}
			aimpos[0] += cen[0] * vol;
			aimpos[1] += cen[1] * vol;
			aimpos[2] += cen[2] * vol;
		}
		for (int m = 0; m < 3; m++) {
			aimpos[m] /= volSum;
		}
	}
	else if (type == 3) {
		//A_base
		for (i = 0; i < n; i++) {
			iElem = sph[i];
			double p[3] = { 0 };
			int ia = -1, ib = -1, ic = -1, id = -1;
			DFC(isNod_in_Tet(iNod, iElem), ia, ib, ic, id);
			projectPointToPlane(
				Nodes[Elems[iElem].form[ib]].pt,
				Nodes[Elems[iElem].form[ic]].pt,
				Nodes[Elems[iElem].form[id]].pt,
				Nodes[Elems[iElem].form[ia]].pt, p);
			aimpos[0] += p[0];
			aimpos[1] += p[1];
			aimpos[2] += p[2];
		}
		for (int m = 0; m < 3; m++) {
			aimpos[m] /= n;
		}
	}

	for (int m = 0; m < 3; m++) {
		d[m] = aimpos[m] - Nodes[iNod].pt[m];				//displacement
		newpos[m] = Nodes[iNod].pt[m] + alpha * d[m];		//new position
	}

	bool moveflag = true;
	int iter = 0;
	while (iter < 6) {
		moveflag = true;
		for (i = 0; i < n; i++) {
			for (int m = 0; m <= 3; m++)
			{
				int iElemNd = Elems[sph[i]].form[m];
				verts[m] = (iElemNd != iNod) ? Nodes[iElemNd].pt : newpos;
			}
			newVolume[i] = tetquality(verts[0], verts[1], verts[2], verts[3], NULL, improve_Metric);
			if (newVolume[i] <= 0) {
				moveflag = false;
				break; // This tet becomes invalid.
			}
		}
		if (moveflag) {
			break;
		}
		else {
			alpha /= 2.0;
			for (int j = 0; j < 3; j++) {
				newpos[j] = Nodes[iNod].pt[j] + alpha * d[j];
			}
			iter++;
		}
	} // while (iter < 6)

	if (moveflag) {
		for (i = 0; i < n; i++) {
			Elems[sph[i]].q = newVolume[i];//use volume
		}

		//update point position
		for (int j = 0; j < 3; j++)
			Nodes[iNod].pt[j] = newpos[j];

		if (type == 3 && lenvec(d) > 1e-6) {
			smooth_diff(iNod, 3);
		}
		return 1;
	}
	return 0;
}

//Smooth for Volume uniformity
int DT::smooth_volume(int iNod, bool equalAngle) {
	int i, m, iElem, iSecond;
	double newpos[3], oldEnergy, newEnergy = DBL_MAX, minq = 1e10;
	double* verts[4];
	std::vector<int> sph;
	std::vector<double> area, oldVolume, newVolume;
	double oldpos[3] = { Nodes[iNod].pt[0],Nodes[iNod].pt[1],Nodes[iNod].pt[2] };

	findSphere(iNod, sph);
	int n = sph.size();

	if (!improve_step) {
		for (i = 0; i < n; i++) {
			if (ishulltet(sph[i])) {
				return 0;
			}

			Elems[sph[i]].q = calVolume(sph[i]);
		}
	}

	//get worse quality
	if (!equalAngle) {
		area.resize(0);
	}
	else {
		area.resize(n);
	}
	newVolume.resize(n);
	oldVolume.resize(n);

	for (i = 0; i < n; i++) {
		iElem = sph[i];
		oldVolume[i] = Elems[iElem].q;

		if (equalAngle) {
			for (m = 0; m < 4; m++) {
				iSecond = Elems[iElem].form[m];
				if (iSecond == iNod) {
					area[i] = calArea(Nodes[Elems[iElem].form[(m + 1) % 4]].pt,
						Nodes[Elems[iElem].form[(m + 2) % 4]].pt, Nodes[Elems[iElem].form[(m + 3) % 4]].pt);
				}
			}
		}
	}
	oldEnergy = getVolEnergy(oldVolume, area);

	int descentNum = 0;
	while (1) {
		descentNum++;//Number of descents
		double VolGrad_initial[3] = { 0 };
		double VolGrad[3] = { 0 };
		double Hessian[9] = { 0 };
		double HessianT[9] = { 0 };
		getVolGrad(iNod, sph, VolGrad_initial, area);
		getHessian(iNod, sph, Hessian, area);
		if (!inverseM(Hessian, HessianT)) {
			return 0;
		}
		vecTimesMatrix13_33(VolGrad_initial, HessianT, VolGrad);

		double alpha = 1;
		constexpr double beta = 0.8;
		constexpr double gamma = 1e-4;
		while (1) {
			//new position
			for (i = 0; i < 3; i++)
				newpos[i] = Nodes[iNod].pt[i] - VolGrad[i] * alpha;
			for (i = 0; i < n; i++) {
				for (int m = 0; m <= 3; m++)
				{
					int iElemNd = Elems[sph[i]].form[m];
					verts[m] = (iElemNd != iNod) ? Nodes[iElemNd].pt : newpos;
				}
				newVolume[i] = tetquality(verts[0], verts[1], verts[2], verts[3], NULL, improve_Metric);
				if (newVolume[i] < 0)
					break;
			}

			if (i == n) {
				//all tet positive now
				newEnergy = getVolEnergy(newVolume, area);
				if (newEnergy <= oldEnergy + gamma * alpha * dot(VolGrad, VolGrad_initial)) {
					break;
				}
			}

			alpha *= beta;

			if (alpha < /*1e-8*/1e-10)
				break;
		}
		if (newEnergy < oldEnergy) {
			//can't improvement more
			for (i = 0; i < n; i++) {
				Elems[sph[i]].q = newVolume[i];
			}

			for (int i = 0; i < 3; i++)
				Nodes[iNod].pt[i] = newpos[i];
			//if (newEnergy / oldEnergy > 0.9999) {
			if (fabs((newEnergy - oldEnergy) / oldEnergy) < 1e-5){
				return 1;
			}
			else {
				oldEnergy = newEnergy;
			}
		}
		else {

			if (descentNum > 1) {
				//export_ring_csv_min(iNod, oldpos, 1);
				return 1;
			}
			else
				return 0;
		}
	}
	return 0;
}

int DT::getVolGrad(int iNod, std::vector<int> sph, double* VolGrad, std::vector<double> area) {
	VolGrad[0] = VolGrad[1] = VolGrad[2] = 0;
	for (int i = 0; i < sph.size(); i++) {
		int j = 0, a, b, c, d;
		for (; j < 4; j++) {
			if (Elems[sph[i]].form[j] == iNod)
				break;
		}
		DFC(j, d, a, b, c);
		double* pa = Nodes[Elems[sph[i]].form[a]].pt;
		double* pb = Nodes[Elems[sph[i]].form[b]].pt;
		double* pc = Nodes[Elems[sph[i]].form[c]].pt;
		double papb[3] = { pb[0] - pa[0],  pb[1] - pa[1],  pb[2] - pa[2] };
		double papc[3] = { pc[0] - pa[0],  pc[1] - pa[1],  pc[2] - pa[2] };
		double ans[3] = { 0 };
		cross(papb, papc, ans);
		if (area.size() == 0) {
			VolGrad[0] += Elems[sph[i]].q * ans[0] / 3.0;
			VolGrad[1] += Elems[sph[i]].q * ans[1] / 3.0;
			VolGrad[2] += Elems[sph[i]].q * ans[2] / 3.0;
		}
		else {
			VolGrad[0] += Elems[sph[i]].q * ans[0] / area[i] / 3.0;
			VolGrad[1] += Elems[sph[i]].q * ans[1] / area[i] / 3.0;
			VolGrad[2] += Elems[sph[i]].q * ans[2] / area[i] / 3.0;
		}
	}
	return 0;
}

int DT::getHessian(int iNod, std::vector<int> sph, double* Hessian, std::vector<double> area) {
	Hessian[0] = Hessian[1] = Hessian[2] = Hessian[3] = Hessian[4] = Hessian[5] = Hessian[6] = Hessian[7] = Hessian[8] = 0;
	for (int i = 0; i < sph.size(); i++) {
		int j = 0, a, b, c, d;
		for (; j < 4; j++) {
			if (Elems[sph[i]].form[j] == iNod)
				break;
		}
		DFC(j, d, a, b, c);
		double* pa = Nodes[Elems[sph[i]].form[a]].pt;
		double* pb = Nodes[Elems[sph[i]].form[b]].pt;
		double* pc = Nodes[Elems[sph[i]].form[c]].pt;
		double papb[3] = { pb[0] - pa[0],  pb[1] - pa[1],  pb[2] - pa[2] };
		double papc[3] = { pc[0] - pa[0],  pc[1] - pa[1],  pc[2] - pa[2] };
		double ans[3] = { 0 };
		double hes[9] = { 0 };
		cross(papb, papc, ans);
		tensorproduct33(ans, ans, hes);
		if (area.size() == 0) {
			for (j = 0; j < 9; j++) {
				Hessian[j] += hes[j] / 18.0;
			}
		}
		else {
			for (j = 0; j < 9; j++) {
				Hessian[j] += hes[j] / area[i] / 18.0;
			}
		}
	}

	for (int r = 0; r < 3; ++r) {
		for (int c = r + 1; c < 3; ++c) {
			double sym = 0.5 * (Hessian[r * 3 + c] + Hessian[c * 3 + r]);
			Hessian[r * 3 + c] = Hessian[c * 3 + r] = sym;
		}
	}
	return 0;
}

int  DT::disturbPnt(const int iNod) {
	if (isbndpnt(iNod))
		return 0;
	std::random_device rd;
	std::default_random_engine eng(rd());
	std::uniform_real_distribution<double> distr(0.0, 1.0);
	std::vector<int> sph;
	findSphere(iNod, sph);
	double pold[3] = { Nodes[iNod].pt[0],Nodes[iNod].pt[1],Nodes[iNod].pt[2] };
	for (int i = 0; i < 10; i++) {
		Nodes[iNod].pt[0] = pold[0] + 1e-6 * distr(eng);
		Nodes[iNod].pt[1] = pold[1] + 1e-6 * distr(eng);
		Nodes[iNod].pt[2] = pold[2] + 1e-6 * distr(eng);
		int j = 0;
		for (j = 0; j < sph.size(); j++) {
			if (ishulltet(sph[j]))
				continue;
			double vol = calVolume(sph[j]);
			if (vol <= 0) {
				break;
			}
		}
		if (j == sph.size()) {
			return 1;
		}
	}

	Nodes[iNod].pt[0] = pold[0];
	Nodes[iNod].pt[1] = pold[1];
	Nodes[iNod].pt[2] = pold[2];
	return 0;
}
int DT::disturbPnt_search(const int iNod, double norm[]) {
	std::vector<int> sph;
	findSphere(iNod, sph);
	double pold[3] = { Nodes[iNod].pt[0],Nodes[iNod].pt[1],Nodes[iNod].pt[2] };
	for (int i = 0; i < 2; i++) {
		double step = 1e-3;
		while (step > 1e-10) {
			Nodes[iNod].pt[0] = pold[0] + step * norm[0];
			Nodes[iNod].pt[1] = pold[1] + step * norm[1];
			Nodes[iNod].pt[2] = pold[2] + step * norm[2];
			int j = 0;
			for (j = 0; j < sph.size(); j++) {
				if (ishulltet(sph[j]))
					continue;
				double vol = calVolume(sph[j]);
				if (vol <= 0) {
					break;
				}
			}
			step /= 2.0;
			if (j == sph.size()) {
				return 1;
			}
		}
		for (int j = 0; j < 3; j++) {
			norm[j] *= -1.0;
		}
	}

	Nodes[iNod].pt[0] = pold[0];
	Nodes[iNod].pt[1] = pold[1];
	Nodes[iNod].pt[2] = pold[2];
	return 0;
}

void DT::calGlobalEnergy(double& minV, double& maxV, int& nTet,
	double& Avg, double& Variance, double& Energy, int Energy_tpye) {
	Avg = Energy = Variance = nTet = 0;
	minV = 1e10, maxV = -1e10;
	double Sum = 0;
	int minidx = 0, maxidx = 0, n;
	for (int i = 0; i < Elems.size(); i++) {
		if (isDelEle(i) || isvirtualtet(i))
			continue;

		if (minV > Elems[i].q) {
			minV = Elems[i].q;
			minidx = i;
		}
		if (maxV < Elems[i].q) {
			maxV = Elems[i].q;
			maxidx = i;
		}
		Sum += Elems[i].q;
		nTet++;
	}
	Avg = Sum / nTet;
	for (int i = 0; i < Elems.size(); i++) {
		if (isDelEle(i) || isvirtualtet(i))
			continue;
		Variance += std::pow((Elems[i].q - Avg), 2);
	}
	Variance /= nTet;

	if (Energy_tpye < 2) {
		std::vector<int> sph;
		std::vector<double> area, Volume;
		for (int iNod = 0; iNod < Nodes.size(); iNod++) {
			if (isbndpnt(iNod) || isDelNod(iNod) || iNod == ghost)
				continue;
			findSphere(iNod, sph);
			n = sph.size();
			Volume.resize(n);
			area.resize(n);
			if (Energy_tpye == 0) {
				area.resize(0);
			}
			for (int i = 0; i < n; i++) {
				int iElem = sph[i];
				if (Elems[iElem].q < 0)
					continue;
				Volume[i] = Elems[iElem].q;

				if (Energy_tpye == 1) {
					for (int m = 0; m < 4; m++) {
						int iSecond = Elems[iElem].form[m];
						if (iSecond == iNod) {
							area[i] = calArea(Nodes[Elems[iElem].form[(m + 1) % 4]].pt,
								Nodes[Elems[iElem].form[(m + 2) % 4]].pt, Nodes[Elems[iElem].form[(m + 3) % 4]].pt);
						}
					}
				}
			}

			Energy += getVolEnergy(Volume, area);
			//printf("%d %lf\n", iNod, Energy);
		}
	}

	meshLogger->debug("minV:{:.6e} maxV:{:.6e} Num:{} Avg:{:.6e} Variance:{:.6e} Energy:{:.6e}",
		minV, maxV, nTet, Avg, Variance, Energy);
	return;
}

double DT::getVolEnergy(std::vector<double> volume, std::vector<double> area) {
	double energy = 0;
	if (area.size() == 0) {
		for (int i = 0; i < volume.size(); i++)
			energy += volume[i] * volume[i];
	}
	else {
		for (int i = 0; i < volume.size(); i++)
			energy += volume[i] * volume[i] / area[i];
	}
	return energy;
}


//#pragma optimize("",off)
int DT::sizeControlPass(double lower, double upper) {
    MeshStageLog stageLog(*this, "Size control", 2);
	int  splitNum = 0, contract = 0;
	improve_step = false;

	//split bndEdge
	if (modifyBnd) {
		for (int i = 0; i < 1; i++) {
			splitNum = splitBndEdgPass(upper);
			if (infolevel > 0) meshLogger->debug("Split    BndEdge : {}", splitNum);

			contract = contractEdgPass(lower);
			
			flipEdgPass(3);

		}
	}

	//split long Edge
	splitNum = splitLongEdgPass(upper);
	if (infolevel > 0) meshLogger->debug("Split    : {}", splitNum);

	contract = contshortEdgPass(lower);

	improve_step = true;

	return splitNum + contract;
}
//#pragma optimize("",on)

int DT::splitBndEdgPass(double upper) {
    MeshStageLog stageLog(*this, "Split boundary edges", 2);
	int n = SurEdgs.size(), splitNum = 0;
	for (int i = 0; i < n; i++) {
		if (isDelSurEdg(i))
			continue;
		if (lockE.count(i))
			continue;
		int p1 = SurEdgs[i].iStart;
		int p2 = SurEdgs[i].iEnd;
		bool splitflag = false;

		if (AniSol.size() == 0) {
			double s1 = Nodes[p1].space;
			double s2 = Nodes[p2].space;
			double s_aim = (s1 + s2) / 2.0;
			double dt = distance(Nodes[p1].pt, Nodes[p2].pt);
			splitflag = dt > s_aim * upper;
		}
		else {
			double m1[6] = { 0 }, m2[6] = { 0 };
			for (int mm = 0; mm < 6; mm++) {
				m1[mm] = AniSol[p1][mm];
				m2[mm] = AniSol[p2][mm];
			}
			double  anilen = cal_ani_length(Nodes[p1].pt, Nodes[p2].pt, m1, m2);

			splitflag = anilen > upper;
			if (!splitflag && SurEdgs[i].face.size() == 2) {
				if (ifSplitBetter(i))
					splitflag = true;
			}
		}
		if (splitflag) {
			int ret = splitEdg(i);
			if (ret > 0) {
				splitNum++;;
			}
		}
	}
	return splitNum;
}

bool DT::ifSplitBetter(int index) {
	int p1 = SurEdgs[index].iStart;
	int p2 = SurEdgs[index].iEnd;

	int f1 = SurEdgs[index].face[0];
	int f2 = SurEdgs[index].face[1];
	int p3 = -1, p4 = -1;

	double pnt[3];
	for (int i = 0; i < 3; i++) {
		pnt[i] = (Nodes[p1].pt[i] + Nodes[p2].pt[i]) * 0.5;
	}

	int newp = addNode(pnt[0], pnt[1], pnt[2], 0);
	Interpolate_met(p1, p2, newp, 0.5);

	for (int j = 0; j < 3; j++) {
		if (SurTris[f1].form[j] != p1 && SurTris[f1].form[j] != p2) {
			p3 = SurTris[f1].form[j];
			break;
		}
	}
	for (int j = 0; j < 3; j++) {
		if (SurTris[f2].form[j] != p1 && SurTris[f2].form[j] != p2) {
			p4 = SurTris[f2].form[j];
			break;
		}
	}

	double AniMetric[18] = { 0 };
	for (int k = 0; k < 6; k++) {
		AniMetric[0 * 6 + k] = AniSol[p1][k];
		AniMetric[1 * 6 + k] = AniSol[p2][k];
		AniMetric[2 * 6 + k] = AniSol[p3][k];
	}

	double q1 = caltri33_ani(Nodes[p1].pt, Nodes[p2].pt, Nodes[p3].pt, AniMetric);

	for (int k = 0; k < 6; k++) {
		AniMetric[0 * 6 + k] = AniSol[p1][k];
		AniMetric[1 * 6 + k] = AniSol[p2][k];
		AniMetric[2 * 6 + k] = AniSol[p4][k];
	}

	double q2 = caltri33_ani(Nodes[p1].pt, Nodes[p2].pt, Nodes[p4].pt, AniMetric);

	for (int k = 0; k < 6; k++) {
		AniMetric[0 * 6 + k] = AniSol[p1][k];
		AniMetric[1 * 6 + k] = AniSol[newp][k];
		AniMetric[2 * 6 + k] = AniSol[p3][k];
	}

	double q11 = caltri33_ani(Nodes[p1].pt, pnt, Nodes[p3].pt, AniMetric);

	for (int k = 0; k < 6; k++) {
		AniMetric[0 * 6 + k] = AniSol[newp][k];
		AniMetric[1 * 6 + k] = AniSol[p2][k];
		AniMetric[2 * 6 + k] = AniSol[p3][k];
	}

	double q12 = caltri33_ani(pnt, Nodes[p2].pt, Nodes[p3].pt, AniMetric);

	for (int k = 0; k < 6; k++) {
		AniMetric[0 * 6 + k] = AniSol[p1][k];
		AniMetric[1 * 6 + k] = AniSol[newp][k];
		AniMetric[2 * 6 + k] = AniSol[p4][k];
	}

	double q21 = caltri33_ani(Nodes[p1].pt, pnt, Nodes[p4].pt, AniMetric);

	for (int k = 0; k < 6; k++) {
		AniMetric[0 * 6 + k] = AniSol[newp][k];
		AniMetric[1 * 6 + k] = AniSol[p2][k];
		AniMetric[2 * 6 + k] = AniSol[p4][k];
	}

	double q22 = caltri33_ani(pnt, Nodes[p2].pt, Nodes[p4].pt, AniMetric);

	DelNod(newp);

	if (std::min(q1, q2) > std::min({ q11, q12, q21, q22 }))
		return false;

	return true;
}

int DT::splitLongEdgPass_noParallel(double upper) {
	int splitNum = 0, n = Elems.size();
	for (int i = 0; i < n; i++) {
		if (isvirtualtet(i) || isDelEle(i) || ishulltet(i))
			continue;

		int longEdgidx = -1;
		double longEedgLen = 0, s_aim;
		//find longest edge
		for (int j = 0; j < 6; j++) {
			int p1 = Elems[i].form[Egid[j][0]];
			int p2 = Elems[i].form[Egid[j][1]];
			if (isBndEdg(p1, p2)) {
				continue;
			}
			double s1 = Nodes[p1].space;
			double s2 = Nodes[p2].space;
			s_aim = (s1 + s2) / 2.0;
			if (AniSol.size() == 0) {
				double dt = distance(Nodes[p1].pt, Nodes[p2].pt);
				if (dt > s_aim * upper) {
					if (dt > longEedgLen) {
						longEedgLen = dt;
						longEdgidx = j;
					}
				}
			}
			else {
				double m1[6] = { 0 }, m2[6] = { 0 };
				for (int mm = 0; mm < 6; mm++) {
					m1[mm] = AniSol[p1][mm];
					m2[mm] = AniSol[p2][mm];
				}
				double anilen = cal_ani_length(Nodes[p1].pt, Nodes[p2].pt, m1, m2);
				//if (isCornerpnt(p1) + isCornerpnt(p2) + isSegmentpnt(p1) + isSegmentpnt(p2) == 1)
				//	anilen *=1.5;
				if (anilen > upper) {
					if (anilen > longEedgLen) {
						longEedgLen = anilen;
						longEdgidx = j;
					}
				}
			}
		}
		//split it
		if (longEdgidx != -1) {
			int p1 = Elems[i].form[Egid[longEdgidx][0]];
			int p2 = Elems[i].form[Egid[longEdgidx][1]];
			double pnt[3] = { 0 };
			for (int k = 0; k < 3; k++) {
				pnt[k] = (Nodes[p1].pt[k] + Nodes[p2].pt[k]) / 2;
			}
			int newp = addNode(pnt[0], pnt[1], pnt[2], s_aim);

			Interpolate_met(p1, p2, newp, 0.5);

			std::vector<int> Shell, Shell_point;
			findShell(i, Egid[longEdgidx][0], Egid[longEdgidx][1], Shell, Shell_point);

			int ret = BW_insert_vertex(newp, Shell, 2, -1, {{p1, p2}});
			if (ret <= 0) {
				DelNod(newp);
			}
			else {
				splitNum++;
				continue;
			}
		}
	}

	return splitNum;
}

//#pragma optimize("",off)
int DT::splitLongEdgPass(double upper) {
    MeshStageLog stageLog(*this, "Split long edges", 2);
    // Insertion grows shared containers and can expand its cavity beyond a
    // partition. Use the serial insertion path, as in TopologicalPass.
    return splitLongEdgPass_noParallel(upper);
}
//#pragma optimize("",on)

int DT::collapsePointLevel(int iNod) {
	if (iNod == ghost)
		return 4;
	if (isCornerpnt(iNod))
		return 3;
	if (isSegmentpnt(iNod))
		return 2;
	if (isFacetpnt(iNod))
		return 1;
	return 0;
}

double DT::contractionEdgeLength(int p1, int p2) {
	if (AniSol.empty()) {
		const double target = 0.5 * (Nodes[p1].space + Nodes[p2].space);
		if (target <= 0.0)
			return DBL_MAX;
		return distance(Nodes[p1].pt, Nodes[p2].pt) / target;
	}

	double m1[6] = { 0.0 }, m2[6] = { 0.0 };
	for (int i = 0; i < 6; ++i) {
		m1[i] = AniSol[p1][i];
		m2[i] = AniSol[p2][i];
	}
	return cal_ani_length(Nodes[p1].pt, Nodes[p2].pt, m1, m2);
}

int DT::contractEdgPass(double lower) {
    MeshStageLog stageLog(*this, "Collapse boundary edges", 2);
	const int edgeCount = static_cast<int>(SurEdgs.size());
	int contract = 0;
	size_t attempts = 0;

	for (int i = 0; i < edgeCount; ++i) {
		if (isDelSurEdg(i) || lockE.count(i))
			continue;

		const int p1 = SurEdgs[i].iStart;
		const int p2 = SurEdgs[i].iEnd;
		if (isCornerpnt(p1) && isCornerpnt(p2))
			continue;
		if (SurEdgs[i].constrain == 0 &&
			(isSegmentpnt(p1) || isCornerpnt(p1)) &&
			(isSegmentpnt(p2) || isCornerpnt(p2)))
			continue;

		const double physicalLength = distance(Nodes[p1].pt, Nodes[p2].pt);
		const bool forceByMinEdge = minEdge != -1 && physicalLength < minEdge * lower;
		if (!forceByMinEdge && contractionEdgeLength(p1, p2) >= lower)
			continue;

		++attempts;
		if (collapseEdg(i) == 1)
			++contract;
	}

	if (infolevel > 0) meshLogger->info("Contract BndEdg: {}/{}", contract, attempts);
	return contract;
}

int DT::contshortEdgPass(double lower) {
    MeshStageLog stageLog(*this, "Collapse short edges", 2);
	const int elemCount = static_cast<int>(Elems.size());
	int contract = 0;
	size_t attempts = 0;

	for (int i = 0; i < elemCount; ++i) {
		if (isvirtualtet(i) || isDelEle(i) || ishulltet(i))
			continue;

		int shortestEdge = -1;
		double shortestLength = DBL_MAX;
		for (int j = 0; j < 6; ++j) {
			const int p1 = Elems[i].form[Egid[j][0]];
			const int p2 = Elems[i].form[Egid[j][1]];
			if (isBndEdg(p1, p2))
				continue;

			const double edgeLength = contractionEdgeLength(p1, p2);
			if (edgeLength < lower && edgeLength < shortestLength) {
				shortestLength = edgeLength;
				shortestEdge = j;
			}
		}

		if (shortestEdge == -1)
			continue;

		const int ia = Egid[shortestEdge][0];
		const int ib = Egid[shortestEdge][1];
		++attempts;
		if (tryDestroyShortEdge(i, ia, ib, 1e-14) == 1)
			++contract;
	}

	if (infolevel > 0) meshLogger->info("Contract MeshEdg: {}/{}", contract, attempts);
	return contract;
}

int DT::flipEdgPass(int nloop) {
    boundaryFlipTrials.clear();
    MeshStageLog stageLog(*this, "Boundary flips", 2);
	if (!modifyBnd) {
        if (infolevel > 0) meshLogger->info("Flip bndEdg: {}/{}", 0, 0);
		return 0;
    }

    // One trial mesh per pass; dt_init resets its state before each candidate.
    std::unique_ptr<DT> trial;
	int nsuccess = 0;
    size_t attempts = 0;
	for (int loop = 0; loop < nloop; loop++) {
		int tpsuc = 0, fail = 0;
		for (int i = 0; i < SurEdgs.size(); i++) {
			if (isDelSurEdg(i) || SurEdgs[i].info > 1 || SurEdgs[i].constrain > 0)
				continue;
			if (lockE.count(i))
				continue;
			if (!ifflipEdg(i))
				continue;

			if (periodic_P.size() != 0) {
				int p1 = SurEdgs[i].iStart;
				int p2 = SurEdgs[i].iEnd;
				if (periodic_P.find(p1) != periodic_P.end() && periodic_P.find(p2) != periodic_P.end()) {
					int eid = -1;
					for (auto it1 : periodic_P[p1]) {
						for (auto it2 : periodic_P[p2]) {
							const auto* boundaryEntry = BndEdg.find(it1, it2);
							if (boundaryEntry && isParallel(Nodes[p1].pt, Nodes[p2].pt, Nodes[it1].pt, Nodes[it2].pt)) {
								const int boundaryIndex = *boundaryEntry;
								eid = boundaryIndex;
								break;
							}
						}
						if (eid != -1) break;
					}
					if (eid != -1) {
						if (!ifflipEdg(eid))
							continue;
					}
				}
			}

			if (flipEdgWithTrial(i, 0, trial)) {
				tpsuc++;
			}
			else {
				fail++;
			}
		}
		nsuccess += tpsuc;
        attempts += tpsuc + fail;
		if (infolevel > 0)
			meshLogger->debug("Boundary flip round: {} of {}, fail: {}", tpsuc, SurEdgs.size(), fail);
		if (tpsuc == 0)
			break;
	}

	// need to update virtual tet
	int hullidx = 0;
	for (int i = 0; i < Elems.size(); i++) {
		if (ishulltet(i)) {
			hullidx = i;
			break;
		}
	}

	int nvirtual = ColorTetNeig(hullidx, virtualID);

    if (infolevel > 0) meshLogger->info("Flip bndEdg: {}/{}", nsuccess, attempts);
	return nsuccess;
}

int DT::canDestroyShortEdge(int iElm, int ia, int ib, double Threshold) {
	if (iElm < 0 || iElm >= static_cast<int>(Elems.size()) || isDelEle(iElm) ||
		ia < 0 || ia >= 4 || ib < 0 || ib >= 4 || ia == ib)
		return 0;

	const int pa = Elems[iElm].form[ia];
	const int pb = Elems[iElm].form[ib];
	if (pa == ghost || pa == pb || isDelNod(pa) || lockV.count(pa) || (pb != ghost && isDelNod(pb)))
		return 0;
    if (improve_step && refinementProtectedPoints.count(pa)) return 0;
    // During optimization, fixed boundary vertices may only be survivors.
    if (improve_step && !modifyBnd && isbndpnt(pa)) return 0;

	const int levelA = collapsePointLevel(pa);
	const int levelB = collapsePointLevel(pb);
	if (levelA > levelB)
		return 0;
	if (isbndpnt(pa) && isbndpnt(pb)) {
		if (!isBndEdg(pa, pb))
			return 0;
	}
	else if (isbndpnt(pa) && !isbndpnt(pb)) {
		return 0;
	}

	double* target = Nodes[pb].pt;
	std::vector<int> shell, shellPoints, sphereA, sphereB;
	findShell(iElm, ia, ib, shell, shellPoints);
	if (shell.empty())
		return 0;
    const double shortEdgeTolerance = shortBoundaryCollapseTolerance(*this, pa, pb, shell);
    if (isCornerpnt(pa) && isCornerpnt(pb) && !(shortEdgeTolerance > 0)) return 0;


	for (int tempE : shell) {
		int ta = -1, tb = -1;
		for (int j = 0; j < 4; ++j) {
			if (Elems[tempE].form[j] == pa)
				ta = j;
			else if (Elems[tempE].form[j] == pb)
				tb = j;
		}
		if (ta == -1 || tb == -1)
			return 0;

		const int neiga = getNeig(tempE, ta);
		const int neigb = getNeig(tempE, tb);
		const int neigaOrd = getNeigOrd(tempE, ta);
		const int neigbOrd = getNeigOrd(tempE, tb);
        if (neiga < 0 || neigb < 0 || neiga >= static_cast<int>(Elems.size()) ||
            neigb >= static_cast<int>(Elems.size()) || isDelEle(neiga) || isDelEle(neigb) ||
            getNeig(neiga, neigaOrd) != tempE || getNeig(neigb, neigbOrd) != tempE) return 0;
		if (Elems[neiga].form[neigaOrd] == Elems[neigb].form[neigbOrd])
			return 0;
	}

	findSphere(pa, sphereA);
	findSphere(pb, sphereB);
    if (!hasValidCollapseLink(*this, pa, pb, sphereA, sphereB, shell)) return 0;

	if (pb != ghost) {
		std::unordered_set<int> neighbours;
		findSphere_pnt(pa, neighbours);
		for (int neighbour : neighbours) {
			if (neighbour == pb || neighbour == ghost)
				continue;
			if (isMeshEdge(pb, neighbour))
				continue;
			if (improve_Metric != VOLUME_SKEWNESS_METRIC && contractionEdgeLength(pb, neighbour) > ani_upper)
				return 0;
		}
	}

	if (isbndpnt(pa)) {
		std::unordered_set<int> surfaceTriangles;
		findSphere_tri(pa, surfaceTriangles);
		const double edgeLength = distance(Nodes[pa].pt, target);
		const double deviationTolerance = std::max(0.01 * edgeLength, shortEdgeTolerance);
		const double minimumNormalCos = std::cos(5.0 * PI / 180.0);
		int previousSegmentPoint = -1;

		for (int tri : surfaceTriangles) {
			int p3 = -1, p4 = -1;
			bool containsPb = false;
			for (int j = 0; j < 3; ++j) {
				const int point = SurTris[tri].form[j];
				if (point == pa)
					continue;
				if (point == pb)
					containsPb = true;
				if (p3 == -1)
					p3 = point;
				else
					p4 = point;
			}
			if (improve_step && !collapsePointOnFace(tri, target)) return 0;
			if (containsPb)
				continue;
			if (p3 == -1 || p4 == -1)
				return 0;

			double oldA[3] = { Nodes[p3].pt[0] - Nodes[pa].pt[0], Nodes[p3].pt[1] - Nodes[pa].pt[1], Nodes[p3].pt[2] - Nodes[pa].pt[2] };
			double oldB[3] = { Nodes[p4].pt[0] - Nodes[pa].pt[0], Nodes[p4].pt[1] - Nodes[pa].pt[1], Nodes[p4].pt[2] - Nodes[pa].pt[2] };
			double newA[3] = { Nodes[p3].pt[0] - target[0], Nodes[p3].pt[1] - target[1], Nodes[p3].pt[2] - target[2] };
			double newB[3] = { Nodes[p4].pt[0] - target[0], Nodes[p4].pt[1] - target[1], Nodes[p4].pt[2] - target[2] };
			double oldNormal[3] = { 0.0 }, newNormal[3] = { 0.0 };
			cross(oldB, oldA, oldNormal);
			cross(newB, newA, newNormal);
			const double oldLength = lenvec(oldNormal);
			const double newLength = lenvec(newNormal);
			if (oldLength <= 1e-14 * dist_max * dist_max || newLength <= 1e-14 * dist_max * dist_max)
				return 0;
			if (dot(oldNormal, newNormal) / (oldLength * newLength) < minimumNormalCos)
				return 0;

			double planeA[3] = { Nodes[p3].pt[0] - Nodes[pa].pt[0], Nodes[p3].pt[1] - Nodes[pa].pt[1], Nodes[p3].pt[2] - Nodes[pa].pt[2] };
			double planeB[3] = { Nodes[p4].pt[0] - Nodes[pa].pt[0], Nodes[p4].pt[1] - Nodes[pa].pt[1], Nodes[p4].pt[2] - Nodes[pa].pt[2] };
			double planeNormal[3] = { 0.0 };
			cross(planeA, planeB, planeNormal);
			const double planeLength = lenvec(planeNormal);
			double displacement[3] = { target[0] - Nodes[pa].pt[0], target[1] - Nodes[pa].pt[1], target[2] - Nodes[pa].pt[2] };
			if (planeLength <= 1e-14 * dist_max * dist_max ||
				std::fabs(dot(planeNormal, displacement)) / planeLength > deviationTolerance)
				return 0;

			if (isSegmentpnt(pa)) {
				for (int point : { p3, p4 }) {
					const int edge = BndEdg.get(pa, point);
					if (edge != -1 && SurEdgs[edge].constrain > 0 && point != pb) {
						if (previousSegmentPoint == -1)
							previousSegmentPoint = point;
						else if (previousSegmentPoint != point)
							return 0;
					}
				}
			}
		}

		if (isSegmentpnt(pa) && previousSegmentPoint != -1 &&
			calArea(Nodes[previousSegmentPoint].pt, Nodes[pa].pt, target) > 1e-2)
			return 0;
	}

	if (pb != ghost) {
		for (int tempE : sphereA) {
			if (ishulltet(tempE) || std::find(shell.begin(), shell.end(), tempE) != shell.end())
				continue;
			const double orientation = dt::GEOM_FUNC::orient3d(
				Elems[tempE].form[0] == pa ? target : Nodes[Elems[tempE].form[0]].pt,
				Elems[tempE].form[1] == pa ? target : Nodes[Elems[tempE].form[1]].pt,
				Elems[tempE].form[3] == pa ? target : Nodes[Elems[tempE].form[3]].pt,
				Elems[tempE].form[2] == pa ? target : Nodes[Elems[tempE].form[2]].pt);
			if (orientation <= Threshold)
				return 0;
		}
	}

	return 1;
}

int DT::canTryDestroyShortEdge(
	int iElm,
	int ia,
	int ib,
	double Threshold,
	int* destroyIa,
	int* keepIb
) {
	if (iElm < 0 || iElm >= static_cast<int>(Elems.size()) ||
		isDelEle(iElm) ||
		ia < 0 || ia >= 4 ||
		ib < 0 || ib >= 4 ||
		ia == ib) {
		return 0;
	}

	const int pa = Elems[iElm].form[ia];
	const int pb = Elems[iElm].form[ib];

	if (pa == pb || isDelNod(pa) || isDelNod(pb))
		return 0;

	const int levelA = collapsePointLevel(pa);
	const int levelB = collapsePointLevel(pb);

	auto accept = [&](int da, int kb) -> int {
		if (!canDestroyShortEdge(iElm, da, kb, Threshold))
			return 0;

		if (destroyIa != nullptr)
			*destroyIa = da;

		if (keepIb != nullptr)
			*keepIb = kb;

		return 1;
		};

	if (levelA < levelB)
		return accept(ia, ib);

	if (levelB < levelA)
		return accept(ib, ia);

	if (accept(ia, ib))
		return 1;

	return accept(ib, ia);
}

int DT::tryDestroyShortEdge(int iElm, int ia, int ib, double Threshold) {
	if (iElm < 0 || iElm >= static_cast<int>(Elems.size()) || ia < 0 || ia >= 4 || ib < 0 || ib >= 4)
		return 0;

	const int pa = Elems[iElm].form[ia];
	const int pb = Elems[iElm].form[ib];
	const int levelA = collapsePointLevel(pa);
	const int levelB = collapsePointLevel(pb);

	if (levelA < levelB)
		return destroyShortEdge(iElm, ia, ib, Threshold);
	if (levelB < levelA)
		return destroyShortEdge(iElm, ib, ia, Threshold);

	int ret = destroyShortEdge(iElm, ia, ib, Threshold);
	if (ret == 0)
		ret = destroyShortEdge(iElm, ib, ia, Threshold);
	return ret;
}

// Directional collapse: delete the vertex at ia and keep the vertex at ib.
int DT::destroyShortEdge(int iElm, int ia, int ib, double Threshold) {
	if (iElm < 0 || iElm >= static_cast<int>(Elems.size()) || isDelEle(iElm) ||
		ia < 0 || ia >= 4 || ib < 0 || ib >= 4 || ia == ib)
		return 0;

	const int pa = Elems[iElm].form[ia];
	const int pb = Elems[iElm].form[ib];
	if (pa == ghost || pa == pb || isDelNod(pa) || lockV.count(pa) || (pb != ghost && isDelNod(pb)))
		return 0;
    if (improve_step && refinementProtectedPoints.count(pa)) return 0;
    // During optimization, fixed boundary vertices may only be survivors.
    if (improve_step && !modifyBnd && isbndpnt(pa)) return 0;

	const int levelA = collapsePointLevel(pa);
	const int levelB = collapsePointLevel(pb);
	if (levelA > levelB)
		return 0;
	if (isbndpnt(pa) && isbndpnt(pb)) {
		if (!isBndEdg(pa, pb))
			return 0;
	}
	else if (isbndpnt(pa) && !isbndpnt(pb)) {
		return 0;
	}

	double* target = Nodes[pb].pt;
	std::vector<int> shell, shellPoints, sphereA, sphereB;
	findShell(iElm, ia, ib, shell, shellPoints);
	if (shell.empty())
		return 0;
    const double shortEdgeTolerance = shortBoundaryCollapseTolerance(*this, pa, pb, shell);
    if (isCornerpnt(pa) && isCornerpnt(pb) && !(shortEdgeTolerance > 0)) return 0;


	// Reject non-manifold reconnections before changing any topology.
	for (int tempE : shell) {
		int ta = -1, tb = -1;
		for (int j = 0; j < 4; ++j) {
			if (Elems[tempE].form[j] == pa)
				ta = j;
			else if (Elems[tempE].form[j] == pb)
				tb = j;
		}
		if (ta == -1 || tb == -1)
			return 0;

		const int neiga = getNeig(tempE, ta);
		const int neigb = getNeig(tempE, tb);
		const int neigaOrd = getNeigOrd(tempE, ta);
		const int neigbOrd = getNeigOrd(tempE, tb);
        if (neiga < 0 || neigb < 0 || neiga >= static_cast<int>(Elems.size()) ||
            neigb >= static_cast<int>(Elems.size()) || isDelEle(neiga) || isDelEle(neigb) ||
            getNeig(neiga, neigaOrd) != tempE || getNeig(neigb, neigbOrd) != tempE) return 0;
		if (Elems[neiga].form[neigaOrd] == Elems[neigb].form[neigbOrd])
			return 0;
	}

	findSphere(pa, sphereA);
	findSphere(pb, sphereB);
    if (!hasValidCollapseLink(*this, pa, pb, sphereA, sphereB, shell)) return 0;

	// Only pa moves. Check edges that are newly created between pb and pa's neighbours.
	if (pb != ghost) {
		std::unordered_set<int> neighbours;
		findSphere_pnt(pa, neighbours);
		for (int neighbour : neighbours) {
			if (neighbour == pb || neighbour == ghost)
				continue;
			if (isMeshEdge(pb, neighbour))
				continue;
			if (improve_Metric != VOLUME_SKEWNESS_METRIC && contractionEdgeLength(pb, neighbour) > ani_upper)
				return 0;
		}
	}

	// Boundary validation is directional, so a failed pa -> pb attempt can safely retry pb -> pa.
	if (isbndpnt(pa)) {
		std::unordered_set<int> surfaceTriangles;
		findSphere_tri(pa, surfaceTriangles);
		const double edgeLength = distance(Nodes[pa].pt, target);
		const double deviationTolerance = std::max(0.01 * edgeLength, shortEdgeTolerance);
		const double minimumNormalCos = std::cos(5.0 * PI / 180.0);
		int previousSegmentPoint = -1;

		for (int tri : surfaceTriangles) {
			int p3 = -1, p4 = -1;
			bool containsPb = false;
			for (int j = 0; j < 3; ++j) {
				const int point = SurTris[tri].form[j];
				if (point == pa)
					continue;
				if (point == pb)
					containsPb = true;
				if (p3 == -1)
					p3 = point;
				else
					p4 = point;
			}
			if (improve_step && !collapsePointOnFace(tri, target)) return 0;
			if (containsPb)
				continue;
			if (p3 == -1 || p4 == -1)
				return 0;

			double oldA[3] = { Nodes[p3].pt[0] - Nodes[pa].pt[0], Nodes[p3].pt[1] - Nodes[pa].pt[1], Nodes[p3].pt[2] - Nodes[pa].pt[2] };
			double oldB[3] = { Nodes[p4].pt[0] - Nodes[pa].pt[0], Nodes[p4].pt[1] - Nodes[pa].pt[1], Nodes[p4].pt[2] - Nodes[pa].pt[2] };
			double newA[3] = { Nodes[p3].pt[0] - target[0], Nodes[p3].pt[1] - target[1], Nodes[p3].pt[2] - target[2] };
			double newB[3] = { Nodes[p4].pt[0] - target[0], Nodes[p4].pt[1] - target[1], Nodes[p4].pt[2] - target[2] };
			double oldNormal[3] = { 0.0 }, newNormal[3] = { 0.0 };
			cross(oldB, oldA, oldNormal);
			cross(newB, newA, newNormal);
			const double oldLength = lenvec(oldNormal);
			const double newLength = lenvec(newNormal);
			if (oldLength <= 1e-14 * dist_max * dist_max || newLength <= 1e-14 * dist_max * dist_max)
				return 0;
			if (dot(oldNormal, newNormal) / (oldLength * newLength) < minimumNormalCos)
				return 0;

			double planeA[3] = { Nodes[p3].pt[0] - Nodes[pa].pt[0], Nodes[p3].pt[1] - Nodes[pa].pt[1], Nodes[p3].pt[2] - Nodes[pa].pt[2] };
			double planeB[3] = { Nodes[p4].pt[0] - Nodes[pa].pt[0], Nodes[p4].pt[1] - Nodes[pa].pt[1], Nodes[p4].pt[2] - Nodes[pa].pt[2] };
			double planeNormal[3] = { 0.0 };
			cross(planeA, planeB, planeNormal);
			const double planeLength = lenvec(planeNormal);
			double displacement[3] = { target[0] - Nodes[pa].pt[0], target[1] - Nodes[pa].pt[1], target[2] - Nodes[pa].pt[2] };
			if (planeLength <= 1e-14 * dist_max * dist_max ||
				std::fabs(dot(planeNormal, displacement)) / planeLength > deviationTolerance)
				return 0;

			if (isSegmentpnt(pa)) {
				for (int point : { p3, p4 }) {
					const int edge = BndEdg.get(pa, point);
					if (edge != -1 && SurEdgs[edge].constrain > 0 && point != pb) {
						if (previousSegmentPoint == -1)
							previousSegmentPoint = point;
						else if (previousSegmentPoint != point)
							return 0;
					}
				}
			}
		}

		if (isSegmentpnt(pa) && previousSegmentPoint != -1 &&
			calArea(Nodes[previousSegmentPoint].pt, Nodes[pa].pt, target) > 1e-2)
			return 0;
	}

	// Moving pa exactly onto pb must preserve positive volume in every tetrahedron not deleted with the shell.
	if (pb != ghost) {
		for (int tempE : sphereA) {
			if (ishulltet(tempE) || std::find(shell.begin(), shell.end(), tempE) != shell.end())
				continue;
			const double orientation = dt::GEOM_FUNC::orient3d(
				Elems[tempE].form[0] == pa ? target : Nodes[Elems[tempE].form[0]].pt,
				Elems[tempE].form[1] == pa ? target : Nodes[Elems[tempE].form[1]].pt,
				Elems[tempE].form[3] == pa ? target : Nodes[Elems[tempE].form[3]].pt,
				Elems[tempE].form[2] == pa ? target : Nodes[Elems[tempE].form[2]].pt);
			if (orientation <= Threshold)
				return 0;
		}
	}

	for (int tempE : shell) {
		int ta = -1, tb = -1;
		for (int j = 0; j < 4; ++j) {
			if (Elems[tempE].form[j] == pa)
				ta = j;
			else if (Elems[tempE].form[j] == pb)
				tb = j;
		}
		const int neiga = getNeig(tempE, ta);
		const int neigb = getNeig(tempE, tb);
		bond(neiga, getNeigOrd(tempE, ta), neigb, getNeigOrd(tempE, tb));
		DelEle(tempE);
	}

	for (int tempE : sphereA) {
		if (isDelEle(tempE))
			continue;
		for (int j = 0; j < 4; ++j) {
			if (Elems[tempE].form[j] == pa) {
				Elems[tempE].form[j] = pb;
				if (pb == ghost) {
					int points[4] = { Elems[tempE].form[(j + 1) % 4], Elems[tempE].form[(j + 2) % 4], Elems[tempE].form[(j + 3) % 4], Elems[tempE].form[j] };
					matchtet(points, tempE);
				}
				break;
			}
		}
	}

	for (int tempE : sphereA) {
		if (isDelEle(tempE))
			continue;
		for (int j = 0; j < 4; ++j)
			setP2T(Elems[tempE].form[j], tempE);
	}
	for (int tempE : sphereB) {
		if (isDelEle(tempE))
			continue;
		for (int j = 0; j < 4; ++j)
			setP2T(Elems[tempE].form[j], tempE);
	}

	for (int point : shellPoints) {
		if (isNod_in_Tet(point, Nodes[point].tet) != -1)
			continue;
		bool found = false;
		for (int tempE = 0; tempE < static_cast<int>(Elems.size()); ++tempE) {
			if (!isDelEle(tempE) && isNod_in_Tet(point, tempE) != -1) {
				Nodes[point].tet = tempE;
				found = true;
				break;
			}
		}
		if (!found)
			DelNod(point);
	}

	DelNod(pa);
	if (improve_step) {
		for (int tempE : sphereA) {
			if (!isDelEle(tempE)) updateQuality(tempE);
		}
		for (int tempE : sphereB) {
			if (!isDelEle(tempE))
				updateQuality(tempE);
		}
	}

	return 1;
}

void DT::Type_Vertex_Edg(double Angle, const Mesh& mesh) {
	// Suspended surface inspection
	for (int i = 0; i < Nodes.size(); i++) {
		if (isDelNod(i) || i == ghost)
			continue;
		if (isNod_in_Tet(i, getP2T(i)) == -1) {
			meshLogger->error("Points {} in a suspended surface, unconnected tetrahedrons!", i);
			//throw EXCEPTIONSTRING(std::string("error exit in") + std::string(__FILE__) + std::to_string(__LINE__));
		}
	}

	if (infolevel > 0) 
		meshLogger->debug("Conforming adaptive angle: {}", Angle);
	// Currently, we consider Angle as the ridge line.
	double angleCheck = Angle;
	for (int index = 0; index < SurEdgs.size(); index++) {
		if (isDelSurEdg(index)) {
			continue;
		}
		if (SurEdgs[index].face.size() != 2) {
			SurEdgs[index].constrain = 1;
			Nodes[SurEdgs[index].iStart].type++;
			Nodes[SurEdgs[index].iEnd].type++;
		}
		else {
			int f1 = SurEdgs[index].face[0];
			int f2 = SurEdgs[index].face[1];

			if (SurTris[f1].parent != SurTris[f2].parent)
			{
				SurEdgs[index].constrain = 1;
				Nodes[SurEdgs[index].iStart].type++;
				Nodes[SurEdgs[index].iEnd].type++;
			}
			else {
				//base on angle
				int p1 = SurEdgs[index].iStart;
				int p2 = SurEdgs[index].iEnd;
				int p3 = -1, p4 = -1;

				for (int i = 0; i < 3; i++) {
					if (SurTris[f1].form[i] != p1 && SurTris[f1].form[i] != p2) {
						p3 = SurTris[f1].form[i];
						break;
					}
				}
				for (int i = 0; i < 3; i++) {
					if (SurTris[f2].form[i] != p1 && SurTris[f2].form[i] != p2) {
						p4 = SurTris[f2].form[i];
						break;
					}
				}

				double n1[3] = { 0 }, n2[3] = { 0 }, Dihedral = 0;
				calnormal(p1, p2, p3, n1);
				calnormal(p1, p4, p2, n2);

				double aa = dot(n1, n2) / (lenvec(n1) * lenvec(n2));
				if (abs(aa) <= 1 && (180 - RADIO2ANGLE(acos(aa)) < Angle)) {
					SurEdgs[index].constrain = 1;
					Nodes[SurEdgs[index].iStart].type++;
					Nodes[SurEdgs[index].iEnd].type++;
				}
			}
		}
	}

	//Determine by input BndEdg
	if (mesh.S.size() != 0) {
		for (int i = 0; i < mesh.S.size(); i++) {
			int p1 = mesh.S[i][0];
			int p2 = mesh.S[i][1];
			int index = BndEdg.get(p1, p2);
			if (index == -1)
				continue;
			if (isDelSurEdg(index)) {
				continue;
			}

			SurEdgs[index].geo = mesh.S[i][2];
			if (SurEdgs[index].constrain == 1) {
				SurEdgs[index].constrain = 2;
				//is constrained bnd edge
				continue;
			}

			SurEdgs[index].constrain = 2;
			Nodes[p1].type++;
			Nodes[p2].type++;
		}
	}

	std::vector<std::unordered_set<int>> pp_neig;
	pp_neig.resize(Nodes.size());
	for (int index = 0; index < SurEdgs.size(); index++) {
		int p1 = SurEdgs[index].iStart;
		int p2 = SurEdgs[index].iEnd;
		pp_neig[p1].insert(p2);
		pp_neig[p2].insert(p1);
	}

	//determine by angle
	for (int iNod = 0; iNod < Nodes.size(); iNod++) {
		if (isSegmentpnt(iNod)) {
			std::unordered_map<int, bool> seen;
			const auto& neig_p = pp_neig[iNod];

			for (auto it : neig_p) {
				if (isCornerpnt(it) || isSegmentpnt(it))
				{
if (auto* boundaryEntry = BndEdg.find(iNod, it))
					{
						const int boundaryIndex = *boundaryEntry;
						int Edgidx = boundaryIndex;
						if (SurEdgs[Edgidx].constrain>0) {
							if (seen.find(it) == seen.end())
							{
								seen[it] = true;
							}
						}
					}
				}
			}
			int p1 = -1, p2 = -1;
			for (auto it : seen) {
				if (p1 == -1) {
					p1 = it.first;
				}
				else {
					p2 = it.first;
				}
			}

			double iNodp1[3] = { Nodes[p1].pt[0] - Nodes[iNod].pt[0],  Nodes[p1].pt[1] - Nodes[iNod].pt[1],  Nodes[p1].pt[2] - Nodes[iNod].pt[2] };
			double iNodp2[3] = { Nodes[p2].pt[0] - Nodes[iNod].pt[0],  Nodes[p2].pt[1] - Nodes[iNod].pt[1],  Nodes[p2].pt[2] - Nodes[iNod].pt[2] };
			double angle = dot(iNodp1, iNodp2) / (lenvec(iNodp1) * lenvec(iNodp2));
			if (angle > -0.996/*std::cos(ANGLE2RADIO(Angle))*/) {
				Nodes[iNod].type++;
			}
		}
	}

	return;
}

int DT::splitEdg(int index, int deep) {
    return splitEdgImpl(index, deep, false);
}

#pragma optimize("",off)
int DT::splitEdgImpl(int index, int deep, bool retryVolume, double fraction, bool fixedEdgePoint) {
    if (index < 0 || index >= static_cast<int>(SurEdgs.size()) || isDelSurEdg(index) ||
        lockE.count(index) || !(fraction > 0 && fraction < 1)) return 0;
    for (int face : SurEdgs[index].face) if (lockF.count(face)) return 0;
    if (!fixedEdgePoint) {
        const int redirected = redirectRectangularSplit(index, deep, retryVolume, fraction);
        if (redirected >= 0) return redirected;
    }
	//split Bnd Edge
	int i, j, newp, srchtet = -1, p1, p2;
	double pnt[3] = { 0 }, space = 0;
	p1 = SurEdgs[index].iStart;
	p2 = SurEdgs[index].iEnd;

	std::vector<int> sph;
	findSphere(p1, sph);
	for (i = 0; i < sph.size(); i++) {
		if (isNod_in_Tet(p2, sph[i]) != -1) {
			srchtet = sph[i];
			break;
		}
	}

	if (srchtet == -1)
		return 0;

	int ia, ib;
	for (int m = 0; m < 4; m++) {
		if (Elems[srchtet].form[m] == p1) {
			ia = m;
		}
		if (Elems[srchtet].form[m] == p2) {
			ib = m;
		}
	}

	std::vector<int> shell, shellp;
	findShell(srchtet, ia, ib, shell, shellp);

	int  manifold;
	std::vector<int> f;

	manifold = SurEdgs[index].face.size();//might non mainfold happen
	f.resize(manifold * 3);
	for (i = 0; i < manifold; i++) {
		f[i] = SurEdgs[index].face[i];
		int p3 = -1;
		for (j = 0; j < 3; j++) {
			if (SurTris[f[i]].form[j] != p1 && SurTris[f[i]].form[j] != p2) {
				p3 = SurTris[f[i]].form[j];
				break;
			}
		}
		if (std::find(shellp.begin(), shellp.end(),p3) == shellp.end()) {
			//printf("%d %d %d\n", BndEdg.get(p1, p2), BndEdg.get(p1, p3), BndEdg.get(p3, p2));
			//printf("%d %d %d %d\n", isMeshEdge(p1, p2) ? 1 : 0, isMeshEdge(p1, p3) ? 1 : 0, isMeshEdge(p3, p2) ? 1 : 0, isMeshFace(p1,p3, p2) ? 1 : 0);
			//checkMeshError();
			meshLogger->warn("Warning: Split Edge, {} {} {}", p1, p2,p3);
			return 0;
		}
	}

	initBWshell = shell.size();
	double oldminVolume_bw = minVolume_bw;
	double shellVol = DBL_MAX;
	for (int i = 0; i < shell.size(); i++) {
		if (ishulltet(shell[i]))
			continue;
		shellVol = std::min(calVolume(shell[i]), shellVol);
	}
	minVolume_bw = std::max(shellVol / 10.0, minVolume_bw);

	for (i = 0; i < 3; i++) {
		pnt[i] = (1 - fraction) * Nodes[p1].pt[i] + fraction * Nodes[p2].pt[i];
	}
	space = (1 - fraction) * Nodes[p1].space + fraction * Nodes[p2].space;
	newp = addNode(pnt[0], pnt[1], pnt[2], space);

	setbndpnt(newp);
	Interpolate_met(p1, p2, newp, fraction);

	//before add steiner point,we need to deltet BndTri connect to Edge
	for (i = 0; i < SurEdgs[index].face.size(); i++) {
		int Fidx = SurEdgs[index].face[i];
		BndTri.erase(SurTris[Fidx].form[0], SurTris[Fidx].form[1], SurTris[Fidx].form[2]);
	}
	BndEdg.erase(p1, p2);

	//Boundary edge splitting allows for lower constraints.
    const int inserted = retryVolume
        ? insertWithVolumeRetry(*this, newp, shell, 3,
            std::max(shellVol / 10.0, oldminVolume_bw * topologyInsertionRetryVolumeRatio), {{p1, p2}}, fixedEdgePoint)
        : BW_insert_vertex(newp, shell, 3, -1, {{p1, p2}}, fixedEdgePoint);
	if (inserted != 1) {
		minVolume_bw = oldminVolume_bw;
		//recover edge min constraints
		DelNod(newp);
		for (i = 0; i < SurEdgs[index].face.size(); i++) {
			int Fidx = SurEdgs[index].face[i];
			BndTri.add(SurTris[Fidx].form[0], SurTris[Fidx].form[1], SurTris[Fidx].form[2], Fidx);
		}
		BndEdg.add(p1, p2, index);
		//meshLogger->debug("Split Bnd Edge {} failed!", index);
		return 0;
	}
	minVolume_bw = oldminVolume_bw;

	// Update live surface counts only after the insertion succeeds.
	for (int face : SurEdgs[index].face)
		--FacetNum[SurTris[face].parent];

	//set new point type
	// F=1 S=3 C=else
	// F F = F
	// F S = F
	// F C = F
	// S S = S
	// S C = S
	// C C = S
	if (SurEdgs[index].constrain>0) {
		Nodes[newp].type = 3;
	}

	//recover edge min constraints
	for (i = 0; i < SurEdgs[index].face.size(); i++) {
		int Fidx = SurEdgs[index].face[i];
		setDelSurTri(Fidx);
	}
	setDelSurEdg(index);
	/********************** update bnd info ***********************/
	int  e1, e2;
	std::vector<int> e;

	e.resize(manifold);
	for (i = manifold; i < manifold * 3; i++) {
		f[i] = SurTris.size();
		SurTris.emplace_back(SurTri());//add new surTri
	}

	//add [p1,newp]
	e1 = SurEdgs.size();
	BndEdg.add(p1, newp, e1);
	SurEdgs.emplace_back(SurEdg());
	SurEdgs[e1].iStart = p1;
	SurEdgs[e1].iEnd = newp;
	SurEdgs[e1].constrain = SurEdgs[index].constrain;
	SurEdgs[e1].geo = SurEdgs[index].geo;
	SurEdgs[e1].info = 0;//don't recover
	SurEdgs[e1].face.resize(manifold);
	for (i = 0; i < manifold; i++)
		SurEdgs[e1].face[i] = f[manifold + i * 2];//first face

	//add [p2,newp]
	e2 = SurEdgs.size();
	BndEdg.add(p2, newp, e2);
	SurEdgs.emplace_back(SurEdg());
	SurEdgs[e2].iStart = p2;
	SurEdgs[e2].iEnd = newp;
	SurEdgs[e2].constrain = SurEdgs[index].constrain;
	SurEdgs[e2].geo = SurEdgs[index].geo;
	SurEdgs[e2].info = 0;//don't recover
	SurEdgs[e2].face.resize(manifold);
	for (i = 0; i < manifold; i++)
		SurEdgs[e2].face[i] = f[manifold + i * 2 + 1];//first face

	//add new edge [newp,f[i].form[x]!=p1,p2]
	for (i = 0; i < manifold; i++) {
		int p3 = -1;
		for (j = 0; j < 3; j++) {
			if (SurTris[f[i]].form[j] != p1 && SurTris[f[i]].form[j] != p2) {
				p3 = SurTris[f[i]].form[j];
				break;
			}
		}
		e[i] = SurEdgs.size();
		BndEdg.add(p3, newp, e[i]);
		SurEdgs.emplace_back(SurEdg());
		SurEdgs[e[i]].iStart = p3;
		SurEdgs[e[i]].iEnd = newp;
		//SurEdgs[e[i]].parent = index;
		SurEdgs[e[i]].info = 0;//don't recover
		SurEdgs[e[i]].face.resize(2);
		SurEdgs[e[i]].face[0] = f[manifold + i * 2];//first face
		SurEdgs[e[i]].face[1] = f[manifold + i * 2 + 1];//first face

		if (!isMeshEdge(p3, newp) && isNod_in_Tet(p3, getP2T(p3)) != -1) {
			int ret = recoverEdge(e[i], 1, 0);
			if (ret != 1)
				throw EXCEPTIONSTRING(std::string("error exit in") + std::string(__FILE__) + std::to_string(__LINE__));
		}
	}
	//updata surTri connect p1
	for (i = manifold; i < manifold * 3; i = i + 2) {
		for (j = 0; j < 3; j++) {
			int parentform = SurTris[f[(i - manifold) / 2]].form[j];
			SurTris[f[i]].form[j] = parentform == p2 ? newp : parentform;
		}
		SurTris[f[i]].parent = f[(i - manifold) / 2];
		for (j = 0; j < 3; j++) {
			int tempE = BndEdg.get(SurTris[f[i]].form[(j + 1) % 3], SurTris[f[i]].form[(j + 2) % 3]);
			//SurTris[f[i]].edgs[j] = tempE;
			if (SurTris[f[i]].form[(j + 1) % 3] != newp && SurTris[f[i]].form[(j + 2) % 3] != newp) {
				for (int k = 0; k < SurEdgs[tempE].face.size(); k++) {
					if (SurEdgs[tempE].face[k] == SurTris[f[i]].parent) {
						SurEdgs[tempE].face[k] = f[i];
						break;
					}
				}
			}
		}
		SurTris[f[i]].info = 0;
		SurTris[f[i]].parent = SurTris[SurTris[f[i]].parent].parent;
		FacetNum[SurTris[f[i]].parent]++;
		BndTri.add(SurTris[f[i]].form[0], SurTris[f[i]].form[1], SurTris[f[i]].form[2], f[i]);//add this sub bnd Tris
	}
	//updata surTri connect p2
	for (i = manifold + 1; i < manifold * 3; i = i + 2) {
		for (j = 0; j < 3; j++) {
			int parentform = SurTris[f[(i - manifold - 1) / 2]].form[j];
			SurTris[f[i]].form[j] = parentform == p1 ? newp : parentform;
		}
		SurTris[f[i]].parent = f[(i - manifold - 1) / 2];
		for (j = 0; j < 3; j++) {
			int tempE = BndEdg.get(SurTris[f[i]].form[(j + 1) % 3], SurTris[f[i]].form[(j + 2) % 3]);
			//SurTris[f[i]].edgs[j] = tempE;
			if (SurTris[f[i]].form[(j + 1) % 3] != newp && SurTris[f[i]].form[(j + 2) % 3] != newp) {
				for (int k = 0; k < SurEdgs[tempE].face.size(); k++) {
					if (SurEdgs[tempE].face[k] == SurTris[f[i]].parent) {
						SurEdgs[tempE].face[k] = f[i];
						break;
					}
				}
			}
		}
		SurTris[f[i]].info = 0;
		SurTris[f[i]].parent = SurTris[SurTris[f[i]].parent].parent;
		FacetNum[SurTris[f[i]].parent]++;
		BndTri.add(SurTris[f[i]].form[0], SurTris[f[i]].form[1], SurTris[f[i]].form[2], f[i]);//add this sub bnd Tris
	}

	//return new point idx
	//	smoothBndPnt_ani(newp);
	//}

	if (/*deep == 0 &&*/periodic_P.size() != 0) {
		if (periodic_P.find(p1) != periodic_P.end() && periodic_P.find(p2) != periodic_P.end()) {
			const auto partners1 = periodic_P[p1];
			const auto partners2 = periodic_P[p2];
			std::unordered_set<int> processedEdges;
			for (auto it1 : partners1) {
				if (it1 == p2)
					continue;
				for (auto it2 : partners2) {
					if (it2 == p1)
						continue;
					if (isParallel(Nodes[p1].pt, Nodes[p2].pt, Nodes[it1].pt, Nodes[it2].pt)) {
						if (auto* boundaryEntry = BndEdg.find(it1, it2)) {
							const int boundaryIndex = *boundaryEntry;
							int eid = boundaryIndex;
							if (!processedEdges.insert(eid).second)
								continue;
							double pairedFraction = fraction;
                            if (SurEdgs[eid].iStart != it1) pairedFraction = 1 - pairedFraction;
                            int ret = splitEdgImpl(eid, 1, retryVolume, pairedFraction, fixedEdgePoint);
							if (ret != 0) {
								if (std::find(periodic_P[ret].begin(), periodic_P[ret].end(), newp) == periodic_P[ret].end())
									periodic_P[ret].push_back(newp);

								if (std::find(periodic_P[newp].begin(), periodic_P[newp].end(), ret) == periodic_P[newp].end())
									periodic_P[newp].push_back(ret);

								continue; // Synchronize every matching periodic edge.
							}
							else {

								int i, srchtet = -1, p1, p2;
								double pnt[3] = { 0 }, space = 0;
								p1 = SurEdgs[eid].iStart;
								p2 = SurEdgs[eid].iEnd;

								std::vector<int> sph;
								findSphere(p1, sph);
								for (i = 0; i < sph.size(); i++) {
									if (isNod_in_Tet(p2, sph[i]) != -1) {
										srchtet = sph[i];
										break;
									}
								}

								if (srchtet == -1)
									return 0;

								int ia, ib;
								for (int m = 0; m < 4; m++) {
									if (Elems[srchtet].form[m] == p1) {
										ia = m;
									}
									if (Elems[srchtet].form[m] == p2) {
										ib = m;
									}
								}

								std::vector<int> shell, shellp;
								findShell(srchtet, ia, ib, shell, shellp);

								initBWshell = shell.size();
								double oldminVolume_bw = minVolume_bw;
								double shellVol = DBL_MAX;
								for (int i = 0; i < shell.size(); i++) {
									if (ishulltet(shell[i]))
										continue;
								}
								// Explicit mesh export is left to the caller.
								meshLogger->warn("The periodicity may be disrupted during splitEdg, {} {}", p1, p2);
							}
						}
						else {
							std::unordered_set<int> Sphere_pnt;
							findSphere_pnt(it1, Sphere_pnt);
							for (auto midp : Sphere_pnt) {
								double mid12[3];
                                for (int k = 0; k < 3; ++k)
                                    mid12[k] = (1 - fraction) * Nodes[it1].pt[k] + fraction * Nodes[it2].pt[k];
								if (distance2(Nodes[midp].pt, mid12)<1e-10) {
									if (std::find(periodic_P[midp].begin(), periodic_P[midp].end(), newp) == periodic_P[midp].end())
										periodic_P[midp].push_back(newp);

									if (std::find(periodic_P[newp].begin(), periodic_P[newp].end(), midp) == periodic_P[newp].end()) 
										periodic_P[newp].push_back(midp);
								
									break;
								}
							}
						}
					}
				}
			}
		}
	}

    synchronizeRectangularSplit(newp, distance(Nodes[p1].pt, Nodes[p2].pt));
	return newp;
}
#pragma optimize("",on)

int DT::collapseEdg(int index) {
	return collapseEdg(index, -1, -1);
}

int DT::canCollapseBoundaryEdgeDirected(int edgeIndex, int deletePoint, int keepPoint) {
	if (edgeIndex < 0 || edgeIndex >= static_cast<int>(SurEdgs.size()) || isDelSurEdg(edgeIndex) || lockE.count(edgeIndex))
		return 0;

	if (deletePoint < 0 || keepPoint < 0 || deletePoint == keepPoint)
		return 0;

	if (isDelNod(deletePoint) || isDelNod(keepPoint))
		return 0;

	if (!isBndEdg(deletePoint, keepPoint))
		return 0;

	int edgeTet = -1;
	std::vector<int> edgeSphere;
	findSphere(deletePoint, edgeSphere);

	for (int tet : edgeSphere) {
		if (isDelEle(tet) || isvirtualtet(tet) || ishulltet(tet))
			continue;

		if (isNod_in_Tet(keepPoint, tet) != -1) {
			edgeTet = tet;
			break;
		}
	}

	if (edgeTet == -1)
		return 0;

	int eia = -1;
	int eib = -1;

	for (int j = 0; j < 4; ++j) {
		if (Elems[edgeTet].form[j] == deletePoint)
			eia = j;
		else if (Elems[edgeTet].form[j] == keepPoint)
			eib = j;
	}

	if (eia == -1 || eib == -1)
		return 0;

	// Directional check: deletePoint -> keepPoint only.
	return canDestroyShortEdge(edgeTet, eia, eib, 1e-14);
}

int DT::collapseEdg(int index, int expectedDelete, int expectedKeep) {
    if (improve_step && !modifyBnd) return 0;
	if (index < 0 || index >= static_cast<int>(SurEdgs.size()) || isDelSurEdg(index) || lockE.count(index))
		return 0;

	int p1 = SurEdgs[index].iStart;
	int p2 = SurEdgs[index].iEnd;

	const int oldP1 = p1;
	const int oldP2 = p2;

	double oldP1Pt[3] = {
		Nodes[p1].pt[0],
		Nodes[p1].pt[1],
		Nodes[p1].pt[2]
	};

	double oldP2Pt[3] = {
		Nodes[p2].pt[0],
		Nodes[p2].pt[1],
		Nodes[p2].pt[2]
	};

	const bool directionalCollapse = (expectedDelete != -1 || expectedKeep != -1);

	if (directionalCollapse) {
		if (expectedDelete == -1 || expectedKeep == -1)
			return 0;

		if (expectedDelete == expectedKeep)
			return 0;

		if (isDelNod(expectedDelete) || isDelNod(expectedKeep))
			return 0;

		if (!isBndEdg(expectedDelete, expectedKeep))
			return 0;
	}

	// ------------------------------------------------------------
	// 1. Locate one tetrahedron containing the boundary edge
	// ------------------------------------------------------------
	int sourceTet = -1;
	std::vector<int> sphere;
	findSphere(p1, sphere);

	for (int tet : sphere) {
		if (isDelEle(tet) || isvirtualtet(tet) || ishulltet(tet))
			continue;

		if (isNod_in_Tet(p2, tet) != -1) {
			sourceTet = tet;
			break;
		}
	}

	if (sourceTet == -1)
		return 0;

	int ia = -1;
	int ib = -1;

	for (int j = 0; j < 4; ++j) {
		if (Elems[sourceTet].form[j] == p1)
			ia = j;
		else if (Elems[sourceTet].form[j] == p2)
			ib = j;
	}

	if (ia == -1 || ib == -1)
		return 0;

	// ------------------------------------------------------------
	// 2. Decide collapse direction
	// ------------------------------------------------------------
	int destroyIa = -1;
	int keepIb = -1;

	if (directionalCollapse) {
		for (int j = 0; j < 4; ++j) {
			if (Elems[sourceTet].form[j] == expectedDelete)
				destroyIa = j;
			else if (Elems[sourceTet].form[j] == expectedKeep)
				keepIb = j;
		}

		if (destroyIa == -1 || keepIb == -1)
			return 0;

		// Directional check: expectedDelete -> expectedKeep only.
		if (!canDestroyShortEdge(sourceTet, destroyIa, keepIb, 1e-14))
			return 0;
	}
	else {
		if (!canTryDestroyShortEdge(sourceTet, ia, ib, 1e-14, &destroyIa, &keepIb))
			return 0;
	}

	const int collapseDelete = Elems[sourceTet].form[destroyIa];
	const int collapseKeep = Elems[sourceTet].form[keepIb];

	// ------------------------------------------------------------
	// 3. Find required periodic paired collapse
	//    Only the master/original collapse searches its periodic pair.
	//    Directional slave collapse must not recurse again.
	// ------------------------------------------------------------
	// Store every paired edge and its required delete -> keep direction.
	std::vector<std::array<int, 3>> requiredPeriodicEdges;
	std::unordered_set<int> periodicEdgeIds;

	if (!directionalCollapse && periodic_P.size() != 0) {
		auto deletePeriodic = periodic_P.find(collapseDelete);
		auto keepPeriodic = periodic_P.find(collapseKeep);

		const bool deleteHasPeriodic = (deletePeriodic != periodic_P.end());
		const bool keepHasPeriodic = (keepPeriodic != periodic_P.end());

		// One endpoint has periodic partner but the other does not:
		// reject to avoid breaking periodic consistency.
		if (deleteHasPeriodic != keepHasPeriodic)
			return 0;

		if (deleteHasPeriodic && keepHasPeriodic) {
			for (int it1 : deletePeriodic->second) {
				if (it1 == collapseKeep || isDelNod(it1))
					continue;

				for (int it2 : keepPeriodic->second) {
					if (it2 == collapseDelete || it1 == it2 || isDelNod(it2))
						continue;

					if (!isParallel(
						Nodes[collapseDelete].pt,
						Nodes[collapseKeep].pt,
						Nodes[it1].pt,
						Nodes[it2].pt
					)) {
						continue;
					}

					const auto* boundaryEntry = BndEdg.find(it1, it2);
					if (!boundaryEntry)
						continue;

					int eid = *boundaryEntry;

					if (!periodicEdgeIds.insert(eid).second)
						continue;

					// Every matching replica must pass before the original is changed.
					if (!canCollapseBoundaryEdgeDirected(eid, it1, it2))
						return 0;
					requiredPeriodicEdges.push_back({ eid, it1, it2 });
				}
			}

			if (requiredPeriodicEdges.empty())
				return 0;
		}
	}

	// ------------------------------------------------------------
	// 4. Collect boundary faces incident to a point
	// ------------------------------------------------------------
	auto collectBoundaryFaces = [&](int point) {
		std::vector<int> faces;
		std::vector<int> pointSphere;

		findSphere(point, pointSphere);

		for (int tet : pointSphere) {
			if (isDelEle(tet))
				continue;

			for (int j = 0; j < 4; ++j) {
				if (Elems[tet].form[j] == point)
					continue;

				int a, b, c, d;
				DFC(j, a, b, c, d);

				b = Elems[tet].form[b];
				c = Elems[tet].form[c];
				d = Elems[tet].form[d];

				if (auto* boundaryEntry = BndTri.find(b, c, d)) {
					const int boundaryIndex = *boundaryEntry;
					int fid = boundaryIndex;
					if (fid >= 0 && !isDelSurTri(fid))
						faces.push_back(fid);
				}
			}
		}

		return faces;
		};

	std::vector<int> surfaceFacesP1 = collectBoundaryFaces(p1);
	std::vector<int> surfaceFacesP2 = collectBoundaryFaces(p2);

	// ------------------------------------------------------------
	// 5. Execute collapse
	//    Critical change:
	//    use destroyShortEdge(sourceTet, destroyIa, keepIb),
	//    not tryDestroyShortEdge(sourceTet, ia, ib).
	// ------------------------------------------------------------
	if (destroyShortEdge(sourceTet, destroyIa, keepIb, 1e-14) == 0)
		return 0;

	std::vector<int> surfaceFaces;

	// After destroyShortEdge, exactly one endpoint should be deleted.
	// Keep the original convention below:
	// p1 = deleted point, p2 = survivor.
	if (isDelNod(p2)) {
		surfaceFaces.swap(surfaceFacesP2);
		std::swap(p1, p2);
	}
	else {
		surfaceFaces.swap(surfaceFacesP1);
	}

	if (!isDelNod(p1) || isDelNod(p2))
		return 0;

	double collapseP1Pt[3] = { 0.0, 0.0, 0.0 };
	double collapseP2Pt[3] = { 0.0, 0.0, 0.0 };

	for (int k = 0; k < 3; ++k) {
		collapseP1Pt[k] = (p1 == oldP1) ? oldP1Pt[k] : oldP2Pt[k];
		collapseP2Pt[k] = (p2 == oldP2) ? oldP2Pt[k] : oldP1Pt[k];
	}

	// ------------------------------------------------------------
	// 6. Remove the two boundary faces incident to the collapsed edge
	// ------------------------------------------------------------
	for (int fid : SurEdgs[index].face) {
		if (isDelSurTri(fid))
			continue;

		BndTri.erase(
			SurTris[fid].form[0],
			SurTris[fid].form[1],
			SurTris[fid].form[2]
		);

		--FacetNum[SurTris[fid].parent];
		setDelSurTri(fid);

		int leftEdge = -1;
		int rightEdge = -1;
		std::vector<int> neighbouringFaces;

		for (int j = 0; j < 3; ++j) {
			if (SurTris[fid].form[j] == p2) {
				rightEdge = BndEdg.get(
					SurTris[fid].form[(j + 1) % 3],
					SurTris[fid].form[(j + 2) % 3]
				);

				setDelSurEdg(rightEdge);
				BndEdg.erase(SurEdgs[rightEdge].iStart, SurEdgs[rightEdge].iEnd);

				for (int face : SurEdgs[rightEdge].face) {
					if (face != fid)
						neighbouringFaces.push_back(face);
				}
			}
			else if (SurTris[fid].form[j] == p1) {
				leftEdge = BndEdg.get(
					SurTris[fid].form[(j + 1) % 3],
					SurTris[fid].form[(j + 2) % 3]
				);

				for (int face : SurEdgs[leftEdge].face) {
					if (face != fid)
						neighbouringFaces.push_back(face);
				}
			}
		}

		if (leftEdge == -1 || rightEdge == -1) {
			throw EXCEPTIONSTRING(
				std::string("error exit in") +
				std::string(__FILE__) +
				std::to_string(__LINE__)
			);
		}

		if (SurEdgs[leftEdge].constrain == 0 && SurEdgs[rightEdge].constrain > 0)
			SurEdgs[leftEdge].constrain = SurEdgs[rightEdge].constrain;

		SurEdgs[leftEdge].face = neighbouringFaces;
	}

	setDelSurEdg(index);
	BndEdg.erase(SurEdgs[index].iStart, SurEdgs[index].iEnd);

	// ------------------------------------------------------------
	// 7. Redirect remaining boundary faces and edges
	//    from deleted point p1 to survivor p2
	// ------------------------------------------------------------
	for (int fid : surfaceFaces) {
		if (isDelSurTri(fid))
			continue;

		BndTri.erase(
			SurTris[fid].form[0],
			SurTris[fid].form[1],
			SurTris[fid].form[2]
		);

		int pa = -1;
		int pb = -1;

		for (int j = 0; j < 3; ++j) {
			if (SurTris[fid].form[j] == p1) {
				SurTris[fid].form[j] = p2;
				pa = SurTris[fid].form[(j + 1) % 3];
				pb = SurTris[fid].form[(j + 2) % 3];
				break;
			}
		}

		BndTri.add(
			SurTris[fid].form[0],
			SurTris[fid].form[1],
			SurTris[fid].form[2],
			fid
		);

		for (int neighbour : { pa, pb }) {
			if (neighbour == -1)
				continue;

			const auto* boundaryEntry = BndEdg.find(p1, neighbour);
			if (!boundaryEntry)
				continue;

			const int edge = *boundaryEntry;

			BndEdg.erase(p1, neighbour);

			if (SurEdgs[edge].iStart == p1)
				SurEdgs[edge].iStart = p2;
			else if (SurEdgs[edge].iEnd == p1)
				SurEdgs[edge].iEnd = p2;

			BndEdg.add(SurEdgs[edge].iStart, SurEdgs[edge].iEnd, edge);
		}
	}

	// ------------------------------------------------------------
	// 8. Update periodic map
	//    Only the master/original collapse updates periodic_P.
	//    Directional paired collapse should not update it independently.
	// ------------------------------------------------------------
	if (!directionalCollapse && periodic_P.size() != 0) {
		auto erasePeriodicValue = [](std::vector<int>& values, int value) {
			values.erase(
				std::remove(values.begin(), values.end(), value),
				values.end()
			);
			};

		auto removePeriodicPoint = [&](int point) {
			auto it = periodic_P.find(point);

			if (it != periodic_P.end()) {
				std::vector<int> partners = it->second;

				for (int partner : partners) {
					auto partnerIt = periodic_P.find(partner);

					if (partnerIt == periodic_P.end())
						continue;

					erasePeriodicValue(partnerIt->second, point);

					if (partnerIt->second.empty())
						periodic_P.erase(partnerIt);
				}

				periodic_P.erase(point);
			}

			for (auto mapIt = periodic_P.begin(); mapIt != periodic_P.end();) {
				erasePeriodicValue(mapIt->second, point);

				if (mapIt->second.empty())
					mapIt = periodic_P.erase(mapIt);
				else
					++mapIt;
			}
			};

		auto addPeriodicPair = [&](int pa, int pb) {
			if (pa == pb || isDelNod(pa) || isDelNod(pb))
				return;

			auto& va = periodic_P[pa];
			if (std::find(va.begin(), va.end(), pb) == va.end())
				va.push_back(pb);

			auto& vb = periodic_P[pb];
			if (std::find(vb.begin(), vb.end(), pa) == vb.end())
				vb.push_back(pa);
			};

		std::vector<int> periodicDeletedPoints;
		std::vector<int> periodicSurvivors;
		for (const auto& pairedEdge : requiredPeriodicEdges) {
			const int requiredPeriodicEdge = pairedEdge[0];
			const int requiredPeriodicP1 = pairedEdge[1];
			const int requiredPeriodicP2 = pairedEdge[2];
			int ret = collapseEdg(requiredPeriodicEdge, requiredPeriodicP1, requiredPeriodicP2);

			if (ret != 0 && isDelNod(requiredPeriodicP1) && !isDelNod(requiredPeriodicP2)) {
				periodicDeletedPoints.push_back(requiredPeriodicP1);
				periodicSurvivors.push_back(requiredPeriodicP2);
			}
			else {
				meshLogger->warn(
					"The periodicity may be disrupted during collapseEdg, {} {}",
					requiredPeriodicP1,
					requiredPeriodicP2
				);
			}
		}

		// Keep the map intact until all directional collapses have been attempted.
		removePeriodicPoint(p1);
		for (int point : periodicDeletedPoints)
			removePeriodicPoint(point);
		for (int survivor : periodicSurvivors)
			addPeriodicPair(p2, survivor);
	}

	return 1;
}

int DT::ifflipEdg(int index, bool qualityDriven) {
    if (index < 0 || index >= static_cast<int>(SurEdgs.size()) || isDelSurEdg(index) ||
        SurEdgs[index].info > 1 || SurEdgs[index].constrain > 0 || lockE.count(index)) return 0;
	int mainfold = SurEdgs[index].face.size();
	if (mainfold != 2)
		return 0;

	int p1 = SurEdgs[index].iStart;
	int p2 = SurEdgs[index].iEnd;
	int f1 = SurEdgs[index].face[0];
	int f2 = SurEdgs[index].face[1];
    if (isDelSurTri(f1) || isDelSurTri(f2) || lockF.count(f1) || lockF.count(f2) ||
        SurTris[f1].parent != SurTris[f2].parent) return 0;
    if (qualityDriven && (!periodic_P.empty() || !AniSol.empty())) return 0;
	int p3 = -1, p4 = -1;

	for (int i = 0; i < 3; i++) {
		if (SurTris[f1].form[i] != p1 && SurTris[f1].form[i] != p2) {
			p3 = SurTris[f1].form[i];
			break;
		}
	}
	for (int i = 0; i < 3; i++) {
		if (SurTris[f2].form[i] != p1 && SurTris[f2].form[i] != p2) {
			p4 = SurTris[f2].form[i];
			break;
		}
	}

	if (p3 < 0 || p4 < 0 || p3 == p4 || BndEdg.find(p3, p4)) return 0;

    BoundaryAngleReject* angleReject = nullptr;
    const std::array<int, 4> vertices = {{p1, p2, p3, p4}};
    if (qualityDriven) {
        constexpr size_t cacheSize = 4096;
        if (boundaryAngleRejects.empty()) boundaryAngleRejects.resize(cacheSize);
        angleReject = &boundaryAngleRejects[static_cast<size_t>(index) & (cacheSize - 1)];
        if (angleReject->valid && angleReject->vertices == vertices) {
            bool same = true;
            for (int k = 0; k < 4; ++k)
                same &= std::memcmp(angleReject->points[k].data(), Nodes[vertices[k]].pt,
                    3 * sizeof(double)) == 0;
            if (same) return 0;
        }
    }

	if (!checkFlipNormal(p1, p2, p3, p4))
		return 0;

	double disedge = segmentSegmentDistance(Nodes[p1].pt, Nodes[p2].pt, Nodes[p3].pt, Nodes[p4].pt);
	if (disedge > 1e-1 * distance(Nodes[p1].pt,Nodes[p2].pt))
		return 0;
	
	// angle check
    double init1[3], init2[3], after1[3], after2[3];
	double min1 = calculateTriangleAngles(Nodes[p1].pt, Nodes[p2].pt, Nodes[p3].pt, init1);
	double min2 = calculateTriangleAngles(Nodes[p1].pt, Nodes[p2].pt, Nodes[p4].pt, init2);

	double min3 = calculateTriangleAngles(Nodes[p1].pt, Nodes[p3].pt, Nodes[p4].pt, after1);
	double min4 = calculateTriangleAngles(Nodes[p2].pt, Nodes[p3].pt, Nodes[p4].pt, after2);

	if (!qualityDriven && (init1[0] + init2[0] >= 170 || init1[1] + init2[1] >= 170)) //179.5
		return 0;

	if (AniSol.size() == 0) {
        if (qualityDriven) {
            if (std::min(min3, min4) + boundarySurfaceAngleAllowance < std::min(min1, min2)) {
                angleReject->vertices = vertices;
                for (int k = 0; k < 4; ++k)
                    std::copy(Nodes[vertices[k]].pt, Nodes[vertices[k]].pt + 3, angleReject->points[k].begin());
                angleReject->valid = true;
                return 0;
            }
        } else if (std::min(min3, min4) <= std::min(min1, min2) + 0.1) return 0;
	}
	else {
		double AniMetric[18] = { 0 };
		for (int k = 0; k < 6; k++) {
			AniMetric[0 * 6 + k] = AniSol[p1][k];
			AniMetric[1 * 6 + k] = AniSol[p2][k];
			AniMetric[2 * 6 + k] = AniSol[p3][k];
		}

		double q1 = caltri33_ani(Nodes[p1].pt, Nodes[p2].pt, Nodes[p3].pt, AniMetric);

		for (int k = 0; k < 6; k++) {
			AniMetric[0 * 6 + k] = AniSol[p1][k];
			AniMetric[1 * 6 + k] = AniSol[p2][k];
			AniMetric[2 * 6 + k] = AniSol[p4][k];
		}

		double q2 = caltri33_ani(Nodes[p1].pt, Nodes[p2].pt, Nodes[p4].pt, AniMetric);

		for (int k = 0; k < 6; k++) {
			AniMetric[0 * 6 + k] = AniSol[p3][k];
			AniMetric[1 * 6 + k] = AniSol[p4][k];
			AniMetric[2 * 6 + k] = AniSol[p1][k];
		}

		double q3 = caltri33_ani(Nodes[p3].pt, Nodes[p4].pt, Nodes[p1].pt, AniMetric);

		for (int k = 0; k < 6; k++) {
			AniMetric[0 * 6 + k] = AniSol[p3][k];
			AniMetric[1 * 6 + k] = AniSol[p4][k];
			AniMetric[2 * 6 + k] = AniSol[p2][k];
		}

		double q4 = caltri33_ani(Nodes[p3].pt, Nodes[p4].pt, Nodes[p2].pt, AniMetric);

		if (std::min(q3, q4) <= std::min(q1, q2) + 1e-3)
			return 0;
	}

	return 1;
}

int DT::checkFlipNormal(int p1, int p2, int p3, int p4) {
    using Vec = Eigen::Vector3d;
    const int ids[4] = {p1, p2, p3, p4};
    for (int id : ids)
        if (id < 0 || id >= static_cast<int>(Nodes.size())) return 0;
    const int cached = cachedFaceFlipGeometry(p1,p2,p3,p4);
    if (cached >= 0) return cached;
    if (!pointOnBoundaryPlane(Nodes[p1].pt, Nodes[p2].pt, Nodes[p3].pt, Nodes[p4].pt)) return 0;
    const Vec origin(Nodes[p1].pt[0], Nodes[p1].pt[1], Nodes[p1].pt[2]);
    std::array<Vec, 4> points;
    double scale = 0;
    for (int i = 0; i < 4; ++i) {
        points[i] = Vec(Nodes[ids[i]].pt[0], Nodes[ids[i]].pt[1], Nodes[ids[i]].pt[2]) - origin;
        if (!points[i].allFinite()) return 0;
        scale = std::max(scale, points[i].cwiseAbs().maxCoeff());
    }
    if (!(scale > 0)) return 0;
    for (auto& point : points) point /= scale;

    // Relative area detects unreliable normals independently of mesh size.
    auto normal = [&](int a, int b, int c, Vec& n, double& length) {
        const Vec ab = points[b] - points[a], ac = points[c] - points[a];
        const double edgeSquared = std::max(ab.squaredNorm(),
            std::max(ac.squaredNorm(), (points[c] - points[b]).squaredNorm()));
        n = ab.cross(ac);
        length = n.norm();
        return length > 1e-12 * edgeSquared;
    };

    Vec old1, old2, next1, next2;
    double oldLength1, oldLength2, nextLength1, nextLength2;
    const bool old1Valid = normal(0, 1, 2, old1, oldLength1);
    const bool old2Valid = normal(1, 0, 3, old2, oldLength2);
    // Always validate the replacement, even if the old patch is degenerate.
    if (!normal(2, 3, 0, next1, nextLength1) || !normal(3, 2, 1, next2, nextLength2)) return 0;
    next1 /= nextLength1;
    next2 /= nextLength2;
    const double newCos = next1.dot(next2);
    if (!old1Valid || !old2Valid) {
        // Consistent normals exclude overlapping/oppositely oriented faces.
        return newCos >= std::cos(ANGLE2RADIO(5.0));
    }

    const double minFaceCos = std::cos(ANGLE2RADIO(30.0));
    const Vec oldPatch = old1 + old2;
    old1 /= oldLength1;
    old2 /= oldLength2;
    if (old1.dot(old2) < minFaceCos || newCos < minFaceCos) return 0;
    // The reversed candidate has exactly the opposite normals; no need to
    // recompute both triangles to choose the common orientation.
    if ((next1 + next2).dot(oldPatch) < 0) {
        next1 = -next1;
        next2 = -next2;
    }
    return std::max(next1.dot(old1), next1.dot(old2)) >= minFaceCos
        && std::max(next2.dot(old1), next2.dot(old2)) >= minFaceCos;
}
//waiting TODO:virtual tet seting
int DT::flipEdg(int index, int deep) {
    if (!ifflipEdg(index)) return 0;
    std::unique_ptr<DT> trial;
    return flipEdgWithTrial(index, deep, trial);
}


// Each physical boundary edge gets one expensive quality trial per active
// metric and optimization call. New vertices/diagonals remain eligible.
int DT::tryBoundaryQualityFlip(int edge) {
    if(edge<0 || edge>=static_cast<int>(SurEdgs.size()) || isDelSurEdg(edge))return 0;
    if(boundaryQualityMetric!=improve_Metric) {
        boundaryQualityTried.clear();boundaryQualityMetric=improve_Metric;
    }
    const auto& e=SurEdgs[edge];
    const auto ends=std::minmax(e.iStart,e.iEnd);
    const uint64_t key=(uint64_t(static_cast<unsigned>(ends.first))<<32)|static_cast<unsigned>(ends.second);
    if(boundaryQualityTried.count(key) || !ifflipEdg(edge,true))return 0;
    return flipEdgWithTrial(edge,0,boundaryQualityTrial,true);
}

int DT::flipEdgWithTrial(int index, int deep, std::unique_ptr<DT>& trial, bool qualityDriven) {
    // Callers have checked ifflipEdg (including the surface objective).
    if (!modifyBnd || improve_Metric == 8) return 0;
	if (deep > 1)
		return 0;
	int p1 = SurEdgs[index].iStart;
	int p2 = SurEdgs[index].iEnd;
    uint64_t qualityEdge=0;
    if(qualityDriven) {
        if(boundaryQualityMetric!=improve_Metric) {
            boundaryQualityTried.clear();boundaryQualityMetric=improve_Metric;
        }
        const auto ends=std::minmax(p1,p2);
        qualityEdge=(uint64_t(static_cast<unsigned>(ends.first))<<32)|static_cast<unsigned>(ends.second);
        if(boundaryQualityTried.count(qualityEdge))return 0;
    }
	int f1 = SurEdgs[index].face[0];
	int f2 = SurEdgs[index].face[1];
	int p3 = -1, p4 = -1, p2_f1_idx = -1, p1_f2_idx = -1;

	for (int i = 0; i < 3; i++) {
		if (SurTris[f1].form[i] != p1 && SurTris[f1].form[i] != p2) {
			p3 = SurTris[f1].form[i];
		}
		else if (SurTris[f1].form[i] == p2) {
			p2_f1_idx = i;
		}
	}
	for (int i = 0; i < 3; i++) {
		if (SurTris[f2].form[i] != p1 && SurTris[f2].form[i] != p2) {
			p4 = SurTris[f2].form[i];
		}
		else if (SurTris[f2].form[i] == p1) {
			p1_f2_idx = i;
		}
	}

	// An existing diagonal would merge distinct surface patches.
	if (p3 < 0 || p4 < 0 || p3 == p4 || BndEdg.find(p3, p4)) return 0;
    if (!checkFlipNormal(p1, p2, p3, p4)) return 0;

	int ia = -1, ib = -1, ic = -1, id = -1;
	int tet = -1, i1 = -1, i2 = -1;
	if (isMeshEdge(p1, p2, &tet)) {
		for (int i = 0; i < 4; i++) {
			if (Elems[tet].form[i] == p1) {
				i1 = i;
			}
			else if (Elems[tet].form[i] == p2) {
				i2 = i;
			}
		}
	}
	else {
		return 0;
	}

	std::vector<int> shell, shell_p;

	findShell(tet, i1, i2, shell, shell_p);

    // Cache the actual cavity, not only the boundary diagonal: an interior
    // flip or a smoother can make a previously rejected proposal useful.
    size_t stamp = static_cast<size_t>(improve_Metric) + 1;
    const auto mix = [&](size_t x) { stamp ^= x + size_t(0x9e3779b9) + (stamp << 6) + (stamp >> 2); };
    std::vector<std::array<int,5>> orderedShell;
    orderedShell.reserve(shell.size());
    for(int t:shell) {
        std::array<int,5> key;
        std::copy(Elems[t].form,Elems[t].form+4,key.begin());
        std::sort(key.begin(),key.begin()+4);key[4]=Elems[t].geo;
        orderedShell.push_back(key);
    }
    std::sort(orderedShell.begin(),orderedShell.end());
    for(const auto& cell:orderedShell) {
        mix(static_cast<size_t>(cell[4]));
        for(int k=0;k<4;++k) {
            const int n=cell[k];mix(static_cast<size_t>(n));
            if(n!=ghost)for(double x:Nodes[n].pt)mix(std::hash<double>{}(x));
        }
    }
    // A new interface may coincide with a shell boundary. Its validation
    // depends on the outside region too, even if the old shell is unchanged.
    std::vector<std::array<int,4>> outsideRegionStamp;
    outsideRegionStamp.reserve(shell.size()*2);
    for (int t:shell) for (int f=0;f<4;++f) {
        const int outside=getNeig(t,f);
        if (std::find(shell.begin(),shell.end(),outside)!=shell.end()) continue;
        std::array<int,4> key; int n=0;
        for (int k=0;k<4;++k) if(k!=f) key[n++]=Elems[t].form[k];
        std::sort(key.begin(),key.begin()+3);
        key[3]=outside<0?std::numeric_limits<int>::min():
            (ishulltet(outside)||isvirtualtet(outside)?virtualID:Elems[outside].geo);
        outsideRegionStamp.push_back(key);
    }
    std::sort(outsideRegionStamp.begin(),outsideRegionStamp.end());
    for (const auto& face:outsideRegionStamp) for(int value:face)mix(static_cast<size_t>(value));
    stamp |= 1;
    auto& stamps = boundaryFlipTrials[index];
    if (!topologyRepairDeferred && stamps[qualityDriven ? 1 : 0] == stamp) return 0;
    stamps[qualityDriven ? 1 : 0] = stamp;
    // Anything rejected by the nondegrading surface mode also fails the
    // stricter body-quality mode on this identical cavity.
    if (!qualityDriven) stamps[1] = stamp;
    double oldWorst = std::numeric_limits<double>::infinity();
    for (int t : shell) if (!ishulltet(t) && !isvirtualtet(t)) {
        const auto& v = Elems[t].form;
        double metric[6] = {};
        if (improve_Metric == 5) getmm(v[0],v[1],v[2],v[3],metric);
        const double q = tetquality(Nodes[v[0]].pt,Nodes[v[1]].pt,
            Nodes[v[2]].pt,Nodes[v[3]].pt,metric,improve_Metric);
        if (!std::isfinite(q)) return 0;
        oldWorst = std::min(oldWorst,q);
    }
    if (!std::isfinite(oldWorst)) return 0;
	double minVolume_flip = DBL_MAX;
	for (int i = 0; i < shell.size(); i++) {
		if (!isvirtualtet(shell[i]) && !ishulltet(shell[i])) {
			double tpvol = calVolume(shell[i]);
			minVolume_flip = std::min(minVolume_flip, tpvol);
		}
	}
	minVolume_flip /= 10.0;
	dt::Mesh mesh;

	int gp = -1;
	std::unordered_map<int, int> nodemp;
	std::vector<int> mpn;
    // Local indices are dense; preserve first-seen input ordering.
    const size_t maxLocalNodes = shell.size() + 2;
    nodemp.reserve(maxLocalNodes);
    mpn.reserve(maxLocalNodes);
    mesh.V.reserve(maxLocalNodes);
    mesh.F.reserve(shell.size() * 2 + 2);
	for (int i = 0; i < shell.size(); ++i) {
		for (int j = 0; j < 4; j++) {
			int ip = Elems[shell[i]].form[j];
			if (!nodemp.emplace(ip, static_cast<int>(mesh.V.size())).second)
				continue;
			if (ip != ghost) {
				mesh.V.push_back({ Nodes[ip].pt[0], Nodes[ip].pt[1], Nodes[ip].pt[2] });
			}
			else {
				gp = mesh.V.size();
				mesh.V.push_back({ 0,0,0 });
			}
			mpn.push_back(ip);
		}

	}

	if (gp != -1) {
		double mid[3] = { 0.0, 0.0, 0.0 };
		for (int i = 0; i < 3; ++i) {
			mid[i] = 0.25 * (
				Nodes[p1].pt[i] +
				Nodes[p2].pt[i] +
				Nodes[p3].pt[i] +
				Nodes[p4].pt[i]
				);
		}

		auto sameFace = [](int a, int b, int c, int x, int y, int z) -> bool {
			return (a == x || a == y || a == z) &&
				(b == x || b == y || b == z) &&
				(c == x || c == y || c == z);
			};

		auto normalizeVec = [&](double n[3]) -> bool {
			double l = lenvec(n);
			if (l <= 1e-14 * dist_max * dist_max) {
				return false;
			}
			n[0] /= l;
			n[1] /= l;
			n[2] /= l;
			return true;
			};

		auto getSolidFaceNormal = [&](int a, int b, int c, double n[3]) -> bool {
			for (int ie : shell) {
				if (ie < 0) continue;
				if (isDelEle(ie)) continue;
				if (ishulltet(ie)) continue;
				if (isvirtualtet(ie)) continue;

				for (int lf = 0; lf < 4; ++lf) {
					int ia0 = -1, ib0 = -1, ic0 = -1, id0 = -1;
					DFC(lf, ia0, ib0, ic0, id0);

					int v0 = Elems[ie].form[ib0];
					int v1 = Elems[ie].form[ic0];
					int v2 = Elems[ie].form[id0];

					if (!sameFace(v0, v1, v2, a, b, c)) {
						continue;
					}

					calnormal(v0, v1, v2, n);

					return normalizeVec(n);
				}
			}

			return false;
			};

		double n1[3] = { 0.0, 0.0, 0.0 };
		double n2[3] = { 0.0, 0.0, 0.0 };

		const bool ok1 = getSolidFaceNormal(p1, p2, p3, n1);
		const bool ok2 = getSolidFaceNormal(p1, p2, p4, n2);

		double dir[3] = { 0.0, 0.0, 0.0 };

		if (ok1 && ok2) {
			dir[0] = -(n1[0] + n2[0]);
			dir[1] = -(n1[1] + n2[1]);
			dir[2] = -(n1[2] + n2[2]);

			double ldir = lenvec(dir);

			// 如果两个法向几乎抵消，退化为只用其中一个面法向的反向。
			if (ldir <= 1e-14) {
				dir[0] = -n1[0];
				dir[1] = -n1[1];
				dir[2] = -n1[2];
				ldir = lenvec(dir);
			}

			if (ldir <= 1e-14) {
				// 极端失败情况：不要制造不可控 ghost 点。
				mesh.V[gp][0] = mid[0];
				mesh.V[gp][1] = mid[1];
				mesh.V[gp][2] = mid[2];
			}
			else {
				dir[0] /= ldir;
				dir[1] /= ldir;
				dir[2] /= ldir;

				double d12 = distance(Nodes[p1].pt, Nodes[p2].pt);
				double d34 = distance(Nodes[p3].pt, Nodes[p4].pt);
				double offset = 0.1 * std::min(d12, d34);

				mesh.V[gp][0] = mid[0] + offset * dir[0];
				mesh.V[gp][1] = mid[1] + offset * dir[1];
				mesh.V[gp][2] = mid[2] + offset * dir[2];
			}
		}
		else {
			return 0;
		}
	}


    // Reuse the shell boundary faces for input construction and rebonding.
    std::vector<std::array<int, 2>> shellBoundary;
    shellBoundary.reserve(shell.size() * 2);
	for (int i = 0; i < shell.size(); i++) {
		for (int j = 0; j < 4; j++) {
			int neig = getNeig(shell[i], j);
			if (std::find(shell.begin(), shell.end(), neig) == shell.end()) {
				DNC(j, ia, ib, ic, id);
				int pa = Elems[shell[i]].form[ib];
				int pb = Elems[shell[i]].form[ic];
				int pc = Elems[shell[i]].form[id];
				mesh.F.push_back({ nodemp[pa],nodemp[pb],nodemp[pc] });
                shellBoundary.push_back({ shell[i], j });
			}

		}
	}
	mesh.F.push_back({ nodemp[p3],nodemp[p4],nodemp[p1] });
	mesh.F.push_back({ nodemp[p3],nodemp[p4],nodemp[p2] });

	dt::Args tempargs;
	tempargs.infolevel = 0;
	tempargs.refine = 0;
	tempargs.optlevel = 1;
	tempargs.optloop = 1;
	tempargs.nthread = num_threads;
	tempargs.constrain = 1;
	tempargs.outlogfile = 0;

    std::map<std::array<double,3>, int> originalPoints;
    for (size_t i=0;i<mesh.V.size();++i)
        if (!originalPoints.emplace(mesh.V[i],mpn[i]).second) return 0;
    if (!trial) {
        trial.reset(new DT());
        // Rejected local trials must not emit errors through the host logger.
        trial->meshLogger = std::make_shared<spdlog::logger>("topology_trial",
            std::make_shared<spdlog::sinks::null_sink_mt>());
    }
    trial->parallelMinPointsPerThread = parallelMinPointsPerThread;
    if(qualityDriven)boundaryQualityTried.insert(qualityEdge);
    try {
        if (!trial->tetrahedralize(mesh, tempargs)) {
            trial.reset();
            meshLogger->debug("Local topology trial rejected");
            return 0;
        }
    } catch (const std::exception& error) {
        trial.reset();
        meshLogger->debug("Local topology trial rejected: {}", error.what());
        return 0;
    } catch (...) {
        trial.reset(); // Discard partially initialized state after an exception.
        meshLogger->debug("Local topology trial rejected");
        return 0;
    }

    if (mesh.V.size() > nodemp.size()) return 0;
    mpn.clear();
    for (const auto& point : mesh.V) {
        const auto it = originalPoints.find(point);
        if (it == originalPoints.end()) return 0;
        mpn.push_back(it->second);
    }

	std::set<int> color;
	for (int i = 0; i < mesh.T.size(); i++) {
		color.insert(mesh.T[i][4]);
	}
	if (color.size() != 2 && mesh.T.size() != 2)
		return 0;

	for (int i = 0; i < mesh.T.size(); i++) {
		if (mpn[mesh.T[i][0]] != ghost && mpn[mesh.T[i][1]] != ghost && mpn[mesh.T[i][2]] != ghost && mpn[mesh.T[i][3]] != ghost) {
			double pa[3] = { mesh.V[mesh.T[i][0]][0],mesh.V[mesh.T[i][0]][1],mesh.V[mesh.T[i][0]][2] };
			double pb[3] = { mesh.V[mesh.T[i][1]][0],mesh.V[mesh.T[i][1]][1],mesh.V[mesh.T[i][1]][2] };
			double pc[3] = { mesh.V[mesh.T[i][2]][0],mesh.V[mesh.T[i][2]][1],mesh.V[mesh.T[i][2]][2] };
			double pd[3] = { mesh.V[mesh.T[i][3]][0],mesh.V[mesh.T[i][3]][1],mesh.V[mesh.T[i][3]][2] };
			double ori = dt::GEOM_FUNC::orient3d(pa, pb, pd, pc);
			if (ori <= minVolume_flip)
				return 0;
		}
	}




	struct Int3 {
		int x, y, z;
		Int3(int a, int b, int c) {
			int vals[3] = { a, b, c };
			std::sort(vals, vals + 3);
			x = vals[0]; y = vals[1]; z = vals[2];
		}
		bool operator==(const Int3& other) const {
			return x == other.x && y == other.y && z == other.z;
		}
	};

	struct Int3Hasher {
		std::size_t operator()(const Int3& k) const {
			std::size_t h1 = std::hash<int>()(k.x);
			std::size_t h2 = std::hash<int>()(k.y);
			std::size_t h3 = std::hash<int>()(k.z);
			return ((h1 ^ (h2 << 1)) >> 1) ^ (h3 << 1);
		}
	};

	// --- 创建临时映射表 ---
	std::unordered_map<Int3, int64_t, Int3Hasher> Tri;
	std::unordered_map<Int3, int, Int3Hasher> checkTri;
    std::unordered_map<Int3,int,Int3Hasher> outerRegions;

    Tri.reserve(shellBoundary.size() + mesh.T.size() * 2);
    checkTri.reserve(shellBoundary.size() + mesh.T.size() * 2);
    for (const auto& face : shellBoundary) {
        const int t = face[0], j = face[1];
        DNC(j, ia, ib, ic, id);
        const Int3 key(Elems[t].form[ib], Elems[t].form[ic], Elems[t].form[id]);
        Tri[key] = (static_cast<int64_t>(getNeig(t, j)) << 2) | getNeigOrd(t, j);
        checkTri.emplace(key, 1);
        outerRegions.emplace(key,ishulltet(t)||isvirtualtet(t)?virtualID:Elems[t].geo);
    }

	//check if dt is right
	for (int i = 0; i < mesh.T.size(); i++) {
		for (int j = 0; j < 4; j++) {
			DNC(j, ia, ib, ic, id);
			int pa = mpn[mesh.T[i][ib]];
			int pb = mpn[mesh.T[i][ic]];
			int pc = mpn[mesh.T[i][id]];
			Int3 query_key(pa, pb, pc);
			++checkTri[query_key];
		}
	}
	for (auto it : checkTri) {
		if (it.second != 2)
			return 0;
	}

    const Int3 newSurface1(p3,p4,p1), newSurface2(p3,p4,p2);
    // The face geometry ID does not determine either adjacent volume ID.
    // Both old triangles must describe the same (possibly exterior) region pair.
    const auto cellRegion = [&](int cell) {
        return ishulltet(cell)||isvirtualtet(cell)?virtualID:Elems[cell].geo;
    };
    const auto orderedPair = [](int a,int b) {
        return std::array<int,2>{{std::min(a,b),std::max(a,b)}};
    };
    std::array<int,2> interfaceRegions;
    for (int oldFaceIndex=0;oldFaceIndex<2;++oldFaceIndex) {
        const auto& face=SurTris[oldFaceIndex?f2:f1].form;
        const Int3 oldFace(face[0],face[1],face[2]);
        std::array<int,2> pair; int count=0;
        for (int cell:shell) for (int side=0;side<4;++side) {
            int v[3],n=0;
            for (int k=0;k<4;++k) if (k!=side) v[n++]=Elems[cell].form[k];
            if (Int3(v[0],v[1],v[2])==oldFace) {
                if (count>=2) { if(infolevel>1)++boundaryRegionChecks.oldPair; return 0; }
                pair[count++]=cellRegion(cell);
            }
        }
        if (count!=2 || (oldFaceIndex && orderedPair(pair[0],pair[1])!=interfaceRegions)) {
            if(infolevel>1)++boundaryRegionChecks.oldPair; return 0;
        }
        interfaceRegions=orderedPair(pair[0],pair[1]);
    }
    std::array<std::vector<int>,2> interfaceOwners;
    bool overlappingInterface=false;
    const int unknownRegion = std::numeric_limits<int>::min();
    std::vector<int> regions(mesh.T.size(),unknownRegion);
    std::vector<std::vector<int>> adjacent(mesh.T.size());
    std::unordered_map<Int3,int,Int3Hasher> owners;
    std::queue<int> pending;
    const auto assign = [&](int cell,int region) {
        if (regions[cell] != unknownRegion) return regions[cell] == region;
        regions[cell]=region;pending.push(cell);return true;
    };
    for (int i=0;i<static_cast<int>(mesh.T.size());++i) {
        for (int k=0;k<4;++k) if (mpn[mesh.T[i][k]]==ghost && !assign(i,virtualID)) {
            if(infolevel>1)++boundaryRegionChecks.outerConflict; return 0;
        }
        for (int f=0;f<4;++f) {
            int v[3],n=0;
            for(int k=0;k<4;++k)if(k!=f)v[n++]=mpn[mesh.T[i][k]];
            const Int3 face(v[0],v[1],v[2]);
            const auto outside=outerRegions.find(face);
            const int interfaceIndex=face==newSurface1?0:face==newSurface2?1:-1;
            if (interfaceIndex>=0) {
                interfaceOwners[interfaceIndex].push_back(i);
                // A disappearing sliver can turn an old shell boundary into
                // the new interface. Its old INSIDE label is no longer valid.
                // Do not seed or propagate across it; validate both sides below.
                overlappingInterface|=outside!=outerRegions.end();
            } else if(outside!=outerRegions.end()) {
                const int region=outside->second;
                if(!assign(i,region)) { if(infolevel>1)++boundaryRegionChecks.outerConflict; return 0; }
            } else {
                const auto it=owners.emplace(face,i);
                if(!it.second){adjacent[i].push_back(it.first->second);adjacent[it.first->second].push_back(i);}
            }
        }
    }
    while(!pending.empty()) {
        const int i=pending.front();pending.pop();
        for(int j:adjacent[i])if(!assign(j,regions[i])) {
            if(infolevel>1)++boundaryRegionChecks.propagation; return 0;
        }
    }
    for (int region:regions) if (region==unknownRegion) {
        if(infolevel>1)++boundaryRegionChecks.unseeded; return 0;
    }
    // Check the actual region on BOTH sides of each new triangle. When it
    // coincides with the shell boundary, the opposite cell is outside the patch.
    for (int faceIndex=0;faceIndex<2;++faceIndex) {
        const auto& cells=interfaceOwners[faceIndex];
        const Int3& key=faceIndex?newSurface2:newSurface1;
        if (cells.empty() || cells.size()>2) { if(infolevel>1)++boundaryRegionChecks.missingFace; return 0; }
        int opposite;
        if (cells.size()==2) opposite=regions[cells[1]];
        else {
            const auto outside=Tri.find(key);
            if (outside==Tri.end() || outside->second<0) { if(infolevel>1)++boundaryRegionChecks.missingFace; return 0; }
            const int cell=static_cast<int>(outside->second>>2);
            if (cell<0 || cell>=static_cast<int>(Elems.size()) || isDelEle(cell)) {
                if(infolevel>1)++boundaryRegionChecks.missingFace; return 0;
            }
            opposite=cellRegion(cell);
        }
        if (orderedPair(regions[cells[0]],opposite)!=interfaceRegions) {
            if(infolevel>1)++boundaryRegionChecks.interfacePair; return 0;
        }
    }
    // Only the exceptional shell/interface overlap needs a volume audit.
    // Permit coordinate roundoff of a flat sliver, not loss of a real region.
    if (overlappingInterface) {
        std::map<int,long double> oldVolume,newVolume;
        for (int cell:shell) if (cellRegion(cell)!=virtualID) oldVolume[cellRegion(cell)]+=calVolume(cell);
        double low[3]={DBL_MAX,DBL_MAX,DBL_MAX},high[3]={-DBL_MAX,-DBL_MAX,-DBL_MAX};
        for (int v:mpn) if (v!=ghost) for (int k=0;k<3;++k) {
            low[k]=std::min(low[k],Nodes[v].pt[k]); high[k]=std::max(high[k],Nodes[v].pt[k]);
        }
        long double diagonal2=0;
        for (int k=0;k<3;++k) diagonal2+=static_cast<long double>(high[k]-low[k])*(high[k]-low[k]);
        const long double roundoff=128*std::numeric_limits<double>::epsilon()*diagonal2*std::sqrt(diagonal2);
        for (int i=0;i<static_cast<int>(mesh.T.size());++i) if (regions[i]!=virtualID) {
            int v[4]; for(int k=0;k<4;++k)v[k]=mpn[mesh.T[i][k]];
            newVolume[regions[i]]+=GEOM_FUNC::orient3d(Nodes[v[0]].pt,Nodes[v[1]].pt,Nodes[v[3]].pt,Nodes[v[2]].pt);
        }
        for (const auto& entry:newVolume) if (!oldVolume.count(entry.first)) oldVolume[entry.first]=0;
        for (const auto& entry:oldVolume) {
            const long double after=newVolume[entry.first];
            const long double tolerance=roundoff+1e-10L*std::max(std::abs(entry.second),std::abs(after));
            if (!std::isfinite(after) || std::abs(after-entry.second)>tolerance) {
                if(infolevel>1)++boundaryRegionChecks.volume; return 0;
            }
        }
    }
    double newWorst=std::numeric_limits<double>::infinity();
    std::vector<double> replacementQuality(mesh.T.size(),-1);
    for(int i=0;i<static_cast<int>(mesh.T.size());++i) {
        if(regions[i]==unknownRegion)return 0;
        if(regions[i]==virtualID)continue;
        int v[4];for(int k=0;k<4;++k)v[k]=mpn[mesh.T[i][k]];
        double metric[6]={};if(improve_Metric==5)getmm(v[0],v[1],v[2],v[3],metric);
        const double q=tetquality(Nodes[v[0]].pt,Nodes[v[1]].pt,Nodes[v[2]].pt,Nodes[v[3]].pt,metric,improve_Metric);
        if(!std::isfinite(q)||!(q>0))return 0;
        replacementQuality[i]=q;newWorst=std::min(newWorst,q);
    }
    const double tolerance=1e-10*std::max(1e-30,std::abs(oldWorst));
    // Interleaved size refinement retains its surface trajectory. The final
    // pure optimization applies the body-quality protection and repair mode.
    if(!std::isfinite(newWorst) || (!topologyRepairDeferred &&
        (qualityDriven ? !(newWorst>oldWorst+tolerance) : newWorst+tolerance<oldWorst)))return 0;

	if (deep == 0 && periodic_P.size() != 0) {
		if (periodic_P.find(p1) != periodic_P.end() && periodic_P.find(p2) != periodic_P.end()) {
			for (auto it1 : periodic_P[p1]) {
				for (auto it2 : periodic_P[p2]) {
					const auto* boundaryEntry = BndEdg.find(it1, it2);
					if (boundaryEntry && isParallel(Nodes[p1].pt, Nodes[p2].pt, Nodes[it1].pt, Nodes[it2].pt)) {
						const int boundaryIndex = *boundaryEntry;
						int eid = boundaryIndex;
						if (eid == index)
							continue;
						if (ifflipEdg(eid, qualityDriven) && flipEdgWithTrial(eid, 1, trial, qualityDriven)) {
							break;
						}
						else {
							return 0;
						}
					}
				}
			}
		}
	}

    if (overlappingInterface && infolevel>1) ++boundaryRegionChecks.overlapAccepted;
	//if it will be correct
	for (int i = 0; i < shell.size(); i++) {
        if (QuantityControl && !ishulltet(shell[i]) && !isvirtualtet(shell[i])) --GeoNum[Elems[shell[i]].geo];
		DelEle(shell[i]);
	}


	for (int i = 0; i < mesh.T.size(); i++) {
		int forghost = 0;
		for (; forghost < 3; forghost++) {
			if (mpn[mesh.T[i][forghost]] == ghost) {
				break;
			}
		}
		DFC(forghost, ia, ib, ic, id);
		int	newE = addElem(mpn[mesh.T[i][ib]], mpn[mesh.T[i][ic]], mpn[mesh.T[i][id]], mpn[mesh.T[i][ia]]);

        Elems[newE].geo=regions[i];
        Elems[newE].q=replacementQuality[i];
        if(QuantityControl && regions[i]!=virtualID)++GeoNum[regions[i]];
		for (int j = 0; j < 4; j++) {
			setP2T(Elems[newE].form[j], newE);
			DNC(j, ia, ib, ic, id);
			int pa = Elems[newE].form[ib];
			int pb = Elems[newE].form[ic];
			int pc = Elems[newE].form[id];
			Int3 query_key(pa, pb, pc);
			auto entry = Tri.emplace(query_key, (static_cast<int64_t>(newE) << 2) | j);
			if (!entry.second) {
				int64_t neiginfo = entry.first->second;
				int neig = neiginfo >> 2;
				int neigo = neiginfo & 3;
				bond(newE, j, neig, neigo);
			}
		}
	}

	//update f1,f2
	BndTri.erase(SurTris[f1].form[0], SurTris[f1].form[1], SurTris[f1].form[2]);
	BndTri.erase(SurTris[f2].form[0], SurTris[f2].form[1], SurTris[f2].form[2]);


	int newf1 = f1;
	int newf2 = f2;
	auto faceEntry1 = BndTri.try_emplace(p3, p4, p1, newf1);
	if (!faceEntry1.second) {
		const int boundaryIndex = *faceEntry1.first;
		setDelSurTri(f1);
		newf1 = boundaryIndex;
	}
	else {
		SurTris[newf1].form[p2_f1_idx] = p4;
	}


	auto faceEntry2 = BndTri.try_emplace(p3, p4, p2, newf2);
	if (!faceEntry2.second) {
		const int boundaryIndex = *faceEntry2.first;
		setDelSurTri(f2);
		newf2 = boundaryIndex;
	}
	else
	{
		SurTris[newf2].form[p1_f2_idx] = p3;
	}

	//update e0,e1,e2
	BndEdg.erase(p1, p2);
	auto edgeEntry = BndEdg.try_emplace(p3, p4, index);
	if (!edgeEntry.second) {
		const int boundaryIndex = *edgeEntry.first;
		setDelSurEdg(index);
		index = boundaryIndex;
		SurEdgs[index].face.push_back(newf1);
		SurEdgs[index].face.push_back(newf2);
	}
	else {
		SurEdgs[index].iStart = p3;
		SurEdgs[index].iEnd = p4;
	}
	SurEdgs[index].info = 0;


	int neigEdg[4] = { -1 };
	neigEdg[0] = BndEdg.get(p1, p4);
	for (int i = 0; i < SurEdgs[neigEdg[0]].face.size(); i++) {
		if (SurEdgs[neigEdg[0]].face[i] == f2) {
			SurEdgs[neigEdg[0]].face[i] = newf1;
			break;
		}
	}

	neigEdg[1] = BndEdg.get(p2, p3);
	for (int i = 0; i < SurEdgs[neigEdg[1]].face.size(); i++) {
		if (SurEdgs[neigEdg[1]].face[i] == f1) {
			SurEdgs[neigEdg[1]].face[i] = newf2;
			break;
		}
	}
	SurTris[f1].info = 0;
	SurTris[f2].info = 0;

	neigEdg[2] = BndEdg.get(p1, p3);
	for (int i = 0; i < SurEdgs[neigEdg[2]].face.size(); i++) {
		if (SurEdgs[neigEdg[2]].face[i] == f1) {
			SurEdgs[neigEdg[2]].face[i] = newf1;
			break;
		}
	}
	neigEdg[3] = BndEdg.get(p2, p4);
	for (int i = 0; i < SurEdgs[neigEdg[3]].face.size(); i++) {
		if (SurEdgs[neigEdg[3]].face[i] == f2) {
			SurEdgs[neigEdg[3]].face[i] = newf2;
			break;
		}
	}


	return 1;
}

int DT::smoothBndPntPass(int loop) {
    if (!modifyBnd) return 0;
	for (int i = 0; i < loop; i++)
		for (int j = 0; j < Nodes.size(); j++)
			smoothBndPnt(j);
	return 0;
}

// constrain boundary vertex
int DT::smoothBndPnt(int iNod) {
    if (!modifyBnd) return 0;
	if (improve_Metric == SUS_METRIC) return 0; // Legacy boundary smoother does not implement SUS.
	if (periodic_P.size() != 0) {
		// Temporarily not smooth
		if (periodic_P.find(iNod) != periodic_P.end())
			return 0;
	}
	if (improve_Metric == 5) {
		// Anisotropic
		return smoothBndPnt_ani(iNod);
	}
	if (!isbndpnt(iNod)) {
		// if it's not boundary vertex
		return 0;
	}
	else if (isCornerpnt(iNod)) {
		// Don't smooth corner vertex
		return 0;
	}
	else if (isSegmentpnt(iNod)) {
		// Smooth Segment vertex
		// find SurEdgs connect to iNod
		int i, m, iElem, iSecond;
		double newpos[3], pernewpos[3], avg[3] = { 0 }, d[3], alpha = 0.1, minq = DBL_MAX;
		double* verts[4];

		std::vector<int> sph, persph;
		std::vector<double> q, perq;
		std::unordered_map<int, bool> seen;

		// ------------------------------------------------------------
		// Periodic paired node
		// ------------------------------------------------------------
		int periNod = -1;
		if (periodic_P.size() != 0) {
			if (periodic_P.find(iNod) != periodic_P.end()) {
				periNod = periodic_P[iNod][0];
			}
		}
		if (periNod == iNod) {
			periNod = -1;
		}

		const int thread_n = omp_get_thread_num();
		if (!tryOccupyNode(iNod, thread_n)) {
			return -1;
		}
		std::vector<int> vecn;
		vecn.push_back(iNod);

		findSphere(iNod, sph);
		int n = sph.size();

		if (periNod != -1) {
			findSphere(periNod, persph);
		}

		int pern = persph.size();

		if (n <= 1) {
			for (auto it : vecn)
				clearOccupyNode(it, thread_n);

			return 0;
		}

		if (periNod != -1 && pern <= 1) {
			for (auto it : vecn)
				clearOccupyNode(it, thread_n);

			return 0;
		}

		// ------------------------------------------------------------
		// Get current worst quality from both cavities
		// ------------------------------------------------------------
		q.resize(n);

		if (periNod != -1) {
			perq.resize(pern);
		}

		for (i = 0; i < n; i++) {
			if (Elems[sph[i]].q >= 0) {
				minq = std::min(minq, Elems[sph[i]].q);
			}
		}

		if (periNod != -1) {
			for (i = 0; i < pern; i++) {
				if (Elems[persph[i]].q >= 0) {
					minq = std::min(minq, Elems[persph[i]].q);
				}
			}
		}

		if (minq == DBL_MAX) {
			for (auto it : vecn)
				clearOccupyNode(it, thread_n);

			return 0;
		}

		// ------------------------------------------------------------
		// Smooth by Laplace on the original segment node
		// Occupying logic is kept exactly in the original style.
		// ------------------------------------------------------------
		for (i = 0; i < n; i++)
		{
			iElem = sph[i];
			for (m = 0; m < 4; m++)
			{
				iSecond = Elems[iElem].form[m];
				vecn.push_back(iSecond);

				if (!tryOccupyNode(iSecond, thread_n)) {
					for (auto it : vecn)
						clearOccupyNode(it, thread_n);
					return -1;
				}

				if (iSecond != iNod)
				{
					if (isCornerpnt(iSecond) || isSegmentpnt(iSecond))
					{
if (auto* boundaryEntry = BndEdg.find(iNod, iSecond))
						{
							const int boundaryIndex = *boundaryEntry;
							int Edgidx = boundaryIndex;
							if (SurEdgs[Edgidx].constrain > 0) {
								if (seen.find(iSecond) == seen.end())
								{
									seen[iSecond] = true;
									avg[0] += Nodes[iSecond].pt[0];
									avg[1] += Nodes[iSecond].pt[1];
									avg[2] += Nodes[iSecond].pt[2];
								}
							}
						}
					}
				}
			}
		}

		// If Error SurEdg FOUND
		if (seen.size() != 2) {
			for (auto it : vecn)
				clearOccupyNode(it, thread_n);
			return 0;
		}

		int p1 = seen.begin()->first;
		int p2 = std::next(seen.begin())->first;

		if (!P_in_Line(Nodes[iNod].pt, Nodes[p1].pt, Nodes[p2].pt))
		{
			for (auto it : vecn)
				clearOccupyNode(it, thread_n);
			return 0;
		}

		// ------------------------------------------------------------
		// Optional periodic-side segment consistency check
		// Does not touch Occupying.
		// ------------------------------------------------------------
		if (periNod != -1) {
			std::unordered_map<int, bool> perSeen;

			for (i = 0; i < pern; i++) {
				iElem = persph[i];

				for (m = 0; m < 4; m++) {
					iSecond = Elems[iElem].form[m];

					if (iSecond != periNod)
					{
						if (isCornerpnt(iSecond) || isSegmentpnt(iSecond))
						{
if (auto* boundaryEntry = BndEdg.find(periNod, iSecond))
							{
								const int boundaryIndex = *boundaryEntry;
								int Edgidx = boundaryIndex;
								if (SurEdgs[Edgidx].constrain > 0) {
									if (perSeen.find(iSecond) == perSeen.end())
									{
										perSeen[iSecond] = true;
									}
								}
							}
						}
					}
				}
			}

			if (perSeen.size() != 2) {
				for (auto it : vecn)
					clearOccupyNode(it, thread_n);
				return 0;
			}

			int pp1 = perSeen.begin()->first;
			int pp2 = std::next(perSeen.begin())->first;

			if (!P_in_Line(Nodes[periNod].pt, Nodes[pp1].pt, Nodes[pp2].pt))
			{
				for (auto it : vecn)
					clearOccupyNode(it, thread_n);
				return 0;
			}
		}

		// ------------------------------------------------------------
		// Candidate movement
		// ------------------------------------------------------------
		for (int m = 0; m < 3; m++)
		{
			avg[m] /= seen.size();							// center of gravity
			d[m] = avg[m] - Nodes[iNod].pt[m];				// displacement
			newpos[m] = Nodes[iNod].pt[m] + alpha * d[m];	// new position

			if (periNod != -1) {
				// This assumes translational periodicity.
				// If periodicity is rotational or reflective,
				// d should be transformed before being applied.
				pernewpos[m] = Nodes[periNod].pt[m] + alpha * d[m];
			}
		}

		// ------------------------------------------------------------
		// Quality-protected line search
		// ------------------------------------------------------------
		bool moveflag = true;
		int iter = 0;
		while (iter < 6) {
			moveflag = true;

			// Check original cavity
			for (i = 0; i < n; i++)
			{
				if (Elems[sph[i]].q < 0)
				{
					continue;
				}

				for (int m = 0; m <= 3; m++)
				{
					int iElemNd = Elems[sph[i]].form[m];
					verts[m] = (iElemNd != iNod) ? Nodes[iElemNd].pt : newpos;
				}

				q[i] = tetquality(
					verts[0], verts[1], verts[2], verts[3],
					NULL,
					improve_Metric
				);

				if (q[i] <= minq) {
					moveflag = false;
					break;
				}
			}

			// Check periodic paired cavity
			if (moveflag && periNod != -1) {
				for (i = 0; i < pern; i++)
				{
					if (Elems[persph[i]].q < 0)
					{
						continue;
					}

					for (int m = 0; m <= 3; m++)
					{
						int iElemNd = Elems[persph[i]].form[m];
						verts[m] = (iElemNd != periNod) ? Nodes[iElemNd].pt : pernewpos;
					}

					perq[i] = tetquality(
						verts[0], verts[1], verts[2], verts[3],
						NULL,
						improve_Metric
					);

					if (perq[i] <= minq) {
						moveflag = false;
						break;
					}
				}
			}

			if (moveflag) {
				break;
			}
			else {
				alpha /= 2.0;

				for (int j = 0; j < 3; j++) {
					newpos[j] = Nodes[iNod].pt[j] + alpha * d[j];

					if (periNod != -1) {
						pernewpos[j] = Nodes[periNod].pt[j] + alpha * d[j];
					}
				}

				iter++;
			}
		}

		if (moveflag) {
			// ------------------------------------------------------------
			// Update qualities of original cavity
			// ------------------------------------------------------------
			for (i = 0; i < n; i++) {
				if (Elems[sph[i]].q != -1)
					Elems[sph[i]].q = q[i];
			}

			// ------------------------------------------------------------
			// Update qualities of periodic paired cavity
			// Do not assume persph.size() == sph.size().
			// ------------------------------------------------------------
			if (periNod != -1) {
				for (i = 0; i < pern; i++) {
					if (Elems[persph[i]].q != -1)
						Elems[persph[i]].q = perq[i];
				}
			}

			// ------------------------------------------------------------
			// Update point positions
			// ------------------------------------------------------------
			for (int j = 0; j < 3; j++)
				Nodes[iNod].pt[j] = newpos[j];

			if (periNod != -1) {
				for (int j = 0; j < 3; j++)
					Nodes[periNod].pt[j] = pernewpos[j];
			}

			for (auto it : vecn)
				clearOccupyNode(it, thread_n);

			return 1;
		}
		else {
			for (auto it : vecn)
				clearOccupyNode(it, thread_n);

			return 0;
		}
	}
else if (isFacetpnt(iNod)) {
	// Smooth Facet vertex
	int i, m, iElem, iSecond;
	double newpos[3], pernewpos[3], avg[3] = { 0 }, d[3], alpha = 0.1, minq = DBL_MAX;
	double* verts[4];

	std::vector<int> sph, persph;
	std::vector<double> q, perq;
	std::unordered_map<int, bool> seen;

	// ------------------------------------------------------------
	// Periodic paired node
	// ------------------------------------------------------------
	int periNod = -1;
	if (periodic_P.size() != 0) {
		if (periodic_P.find(iNod) != periodic_P.end()) {
			periNod = periodic_P[iNod][0];
		}
	}
	if (periNod == iNod) {
		periNod = -1;
	}

	const int thread_n = omp_get_thread_num();
	if (!tryOccupyNode(iNod, thread_n)) {
		return -1;
	}

	std::vector<int> vecn;
	vecn.push_back(iNod);

	findSphere(iNod, sph);
	int n = sph.size();

	if (periNod != -1) {
		findSphere(periNod, persph);
	}
	int pern = persph.size();

	if (n <= 1) {
		for (auto it : vecn)
			clearOccupyNode(it, thread_n);
		return 0;
	}

	if (periNod != -1 && pern <= 1) {
		for (auto it : vecn)
			clearOccupyNode(it, thread_n);
		return 0;
	}

	// ------------------------------------------------------------
	// Get current worst quality from both cavities
	// ------------------------------------------------------------
	q.resize(n);

	if (periNod != -1) {
		perq.resize(pern);
	}

	for (i = 0; i < n; i++) {
		if (Elems[sph[i]].q >= 0) {
			minq = std::min(minq, Elems[sph[i]].q);
		}
	}

	if (periNod != -1) {
		for (i = 0; i < pern; i++) {
			if (Elems[persph[i]].q >= 0) {
				minq = std::min(minq, Elems[persph[i]].q);
			}
		}
	}

	if (minq == DBL_MAX) {
		for (auto it : vecn)
			clearOccupyNode(it, thread_n);
		return 0;
	}

	// ------------------------------------------------------------
	// Smooth by Laplace on the original facet node
	// Occupying logic is kept in the original style.
	// ------------------------------------------------------------
	for (i = 0; i < n; i++)
	{
		iElem = sph[i];
		for (m = 0; m < 4; m++)
		{
			iSecond = Elems[iElem].form[m];
			vecn.push_back(iSecond);

			if (!tryOccupyNode(iSecond, thread_n)) {
				for (auto it : vecn)
					clearOccupyNode(it, thread_n);
				return -1;
			}

			if (iSecond != iNod)
			{
				if (isbndpnt(iSecond)) {
					if (isBndEdg(iNod, iSecond)) {
						if (seen.find(iSecond) == seen.end())
						{
							seen[iSecond] = true;
							avg[0] += Nodes[iSecond].pt[0];
							avg[1] += Nodes[iSecond].pt[1];
							avg[2] += Nodes[iSecond].pt[2];
						}
					}
				}
			}
		}
	}

	// Avoid division by zero.
	if (seen.size() == 0) {
		for (auto it : vecn)
			clearOccupyNode(it, thread_n);
		return 0;
	}

	// ------------------------------------------------------------
	// Candidate movement
	// ------------------------------------------------------------
	for (int m = 0; m < 3; m++)
	{
		avg[m] /= seen.size();							// center of gravity
		d[m] = avg[m] - Nodes[iNod].pt[m];				// displacement
		newpos[m] = Nodes[iNod].pt[m] + alpha * d[m];	// new position

		if (periNod != -1) {
			// This assumes translational periodicity.
			// If periodicity is rotational or reflective,
			// d should be transformed before being applied.
			pernewpos[m] = Nodes[periNod].pt[m] + alpha * d[m];
		}
	}

	// ------------------------------------------------------------
	// Quality-protected line search
	// ------------------------------------------------------------
	bool moveflag = true;
	int iter = 0;

	while (iter < 6) {
		moveflag = true;

		// Check original cavity
		for (i = 0; i < n; i++)
		{
			if (Elems[sph[i]].q < 0)
			{
				continue;
			}

			for (int m = 0; m <= 3; m++)
			{
				int iElemNd = Elems[sph[i]].form[m];
				verts[m] = (iElemNd != iNod) ? Nodes[iElemNd].pt : newpos;
			}

			q[i] = tetquality(
				verts[0], verts[1], verts[2], verts[3],
				NULL,
				improve_Metric
			);

			if (q[i] <= minq) {
				moveflag = false;
				break; // This tet becomes invalid.
			}
		}

		// Check periodic paired cavity
		if (moveflag && periNod != -1) {
			for (i = 0; i < pern; i++)
			{
				if (Elems[persph[i]].q < 0)
				{
					continue;
				}

				for (int m = 0; m <= 3; m++)
				{
					int iElemNd = Elems[persph[i]].form[m];
					verts[m] = (iElemNd != periNod) ? Nodes[iElemNd].pt : pernewpos;
				}

				perq[i] = tetquality(
					verts[0], verts[1], verts[2], verts[3],
					NULL,
					improve_Metric
				);

				if (perq[i] <= minq) {
					moveflag = false;
					break;
				}
			}
		}

		if (moveflag) {
			break;
		}
		else {
			alpha /= 2.0;

			for (int j = 0; j < 3; j++) {
				newpos[j] = Nodes[iNod].pt[j] + alpha * d[j];

				if (periNod != -1) {
					pernewpos[j] = Nodes[periNod].pt[j] + alpha * d[j];
				}
			}

			iter++;
		}
	}

	if (moveflag) {
		// ------------------------------------------------------------
		// Update qualities of original cavity
		// ------------------------------------------------------------
		for (i = 0; i < n; i++) {
			if (Elems[sph[i]].q != -1)
				Elems[sph[i]].q = q[i];
		}

		// ------------------------------------------------------------
		// Update qualities of periodic paired cavity
		// Do not assume persph.size() == sph.size().
		// ------------------------------------------------------------
		if (periNod != -1) {
			for (i = 0; i < pern; i++) {
				if (Elems[persph[i]].q != -1)
					Elems[persph[i]].q = perq[i];
			}
		}

		// ------------------------------------------------------------
		// Update point positions
		// ------------------------------------------------------------
		for (int j = 0; j < 3; j++)
			Nodes[iNod].pt[j] = newpos[j];

		if (periNod != -1) {
			for (int j = 0; j < 3; j++)
				Nodes[periNod].pt[j] = pernewpos[j];
		}

		for (auto it : vecn)
			clearOccupyNode(it, thread_n);

		return 1;
	}
	else {
		for (auto it : vecn)
			clearOccupyNode(it, thread_n);

		return 0;
	}
	}
	return 0;
}

// Legacy anisotropic boundary-point smoothing. Kept for reference.
int DT::smoothBndPnt_ani(int iNod) {
    if (!modifyBnd) return 0;
	if (!isbndpnt(iNod)) {
		// if it's not boundary vertex
		return 0;
	}
	else if (isCornerpnt(iNod)) {
		// Don't smooth corner vertex
		return 0;
	}
	else if (isSegmentpnt(iNod)) {
		// Smooth Segment vertex
		// find SurEdgs connect to iNod
		int i, m, iElem, iSecond;
		double pernewpos[3],newpos[3], d[3], alpha = 1, minq = DBL_MAX;//alpha is smooth Gradient
		double* verts[4];
		std::vector<int> sph,persph;
		std::vector<double> q,perq;
		std::unordered_map<int, bool> seen;

		int periNod = -1;
		if (periodic_P.size() != 0) {
			if (periodic_P.find(iNod) != periodic_P.end()) {
				periNod = periodic_P[iNod][0];
			}
		}

		findSphere(iNod, sph);
		int n = sph.size(),pern=-1;
		//get worse quality
		q.resize(n);
		for (i = 0; i < n; i++) {
			if (Elems[sph[i]].q >= 0) {
				minq = std::min(minq, Elems[sph[i]].q);
			}
		}
		if (periNod != -1) {
			findSphere(periNod, persph);
			pern = persph.size();
			perq.resize(pern);
			for (i = 0; i < pern; i++) {
				if (Elems[persph[i]].q >= 0) {
					minq = std::min(minq, Elems[persph[i]].q);
				}
			}
		}

		//smooth by laplace
		for (i = 0; i < n; i++)
		{
			iElem = sph[i];
			for (m = 0; m < 4; m++)
			{
				iSecond = Elems[iElem].form[m];
				if (iSecond != iNod)
				{
					if (isCornerpnt(iSecond) || isSegmentpnt(iSecond))
					{
if (auto* boundaryEntry = BndEdg.find(iNod, iSecond))
						{
							const int boundaryIndex = *boundaryEntry;
							int Edgidx = boundaryIndex;
							if (SurEdgs[Edgidx].constrain>0) {
								if (seen.find(iSecond) == seen.end())
								{
									seen[iSecond] = true;
								}
							}
						}
					}
				}
			}
		}

		int p1 = -1, p2 = -1;
		for (auto it : seen) {
			if (p1 == -1)
				p1 = it.first;
			else
				p2 = it.first;
		}

		double m1[6] = { 0 }, m2[6] = { 0 }, m0[6] = { 0 };
		for (int mm = 0; mm < 6; mm++) {
			m0[mm] = AniSol[iNod][mm];
			m1[mm] = AniSol[p1][mm];
			m2[mm] = AniSol[p2][mm];
		}

		// 初始二分区间
		double left = 0.0, right = 1.0;
		constexpr double tol = 1e-6;
		constexpr int max_iter = 30;

		double  pos[3];
		double* A = Nodes[p1].pt;
		double* B = Nodes[p2].pt;
		for (int iter = 0; iter < max_iter; iter++) {
			double mid = 0.5 * (left + right);

			// 插值得到候选点
			for (int i = 0; i < 3; i++)
				pos[i] = (1 - mid) * A[i] + mid * B[i];

			double len1 = cal_ani_length(A, pos, m1, m0);
			double len2 = cal_ani_length(B, pos, m2, m0);

			double diff = len1 - len2;
			if (fabs(diff) < tol)
				break;

			if (diff > 0)
				right = mid;
			else
				left = mid;
		}

		double projected[3] = { pos[0], pos[1], pos[2] };
		double proj_tol = 0.3 * distance(A, B);
		if (project_segment_point_to_fine_mesh(pos, projected, proj_tol)) {
			minq = std::min(minq, 1e-10);
		}

		for (int m = 0; m < 3; m++)
		{				//center of gravity
			d[m] = projected[m] - Nodes[iNod].pt[m];				//displacement
			newpos[m] = Nodes[iNod].pt[m] + alpha * d[m];	//new position
			if (periNod != -1) {
				pernewpos[m] = Nodes[periNod].pt[m] + alpha * d[m];
			}
		}

		int e1 = BndEdg.get(p1, iNod);
		int e2 = BndEdg.get(p2, iNod);
		std::vector<int> chkF;

		for (auto it : SurEdgs[e1].face)
			chkF.push_back(it);
		for (auto it : SurEdgs[e2].face)
			chkF.push_back(it);

		double oldNormal[4][3] = { 0.0 };
		double oldNormalLen[4] = { 0.0 };

		for (int fi = 0; fi < (int)chkF.size(); fi++) {
			int iTri = chkF[fi];

			int p0 = SurTris[iTri].form[0];
			int p1 = SurTris[iTri].form[1];
			int p2 = SurTris[iTri].form[2];

			double* v0 = Nodes[p0].pt;
			double* v1 = Nodes[p1].pt;
			double* v2 = Nodes[p2].pt;

			double e01[3] = {
				v1[0] - v0[0],
				v1[1] - v0[1],
				v1[2] - v0[2]
			};

			double e02[3] = {
				v2[0] - v0[0],
				v2[1] - v0[1],
				v2[2] - v0[2]
			};

			cross(e01, e02, oldNormal[fi]);
			oldNormalLen[fi] = lenvec(oldNormal[fi]);

			if (oldNormalLen[fi] <= 1e-30) return 0;
		}

		bool moveflag = true;
		int iter = 0;
		while (iter < 6) {
			moveflag = true;
			for (i = 0; i < n; i++)
			{
				if (Elems[sph[i]].q < 0)
				{
					continue;
				}
				for (int m = 0; m <= 3; m++)
				{
					int iElemNd = Elems[sph[i]].form[m];
					verts[m] = (iElemNd != iNod) ? Nodes[iElemNd].pt : newpos;
				}

				double AniMetric[6] = { 0 };
				getmm(Elems[sph[i]].form[0], Elems[sph[i]].form[1], Elems[sph[i]].form[2], Elems[sph[i]].form[3], AniMetric);

				q[i] = tetquality(verts[0], verts[1], verts[2], verts[3], AniMetric, improve_Metric);

				if (q[i] <= minq) {
					moveflag = false;
					break; // This tet becomes invalid.
				}
			}
			if(moveflag && periNod != -1) {
				for (i = 0; i < pern; i++)
				{
					if (Elems[persph[i]].q < 0)
					{
						continue;
					}
					for (int m = 0; m <= 3; m++)
					{
						int iElemNd = Elems[persph[i]].form[m];
						verts[m] = (iElemNd != periNod) ? Nodes[iElemNd].pt : pernewpos;
					}

					double AniMetric[6] = { 0 };
					getmm(Elems[persph[i]].form[0], Elems[persph[i]].form[1], Elems[persph[i]].form[2], Elems[persph[i]].form[3], AniMetric);

					perq[i] = tetquality(verts[0], verts[1], verts[2], verts[3], AniMetric, improve_Metric);

					if (perq[i] <= minq) {
						moveflag = false;
						break; // This tet becomes invalid.
					}
				}
			}
			if (moveflag) {
				for (int fi = 0; fi < (int)chkF.size(); fi++) {
					int iTri = chkF[fi];

					int p0 = SurTris[iTri].form[0];
					int p1 = SurTris[iTri].form[1];
					int p2 = SurTris[iTri].form[2];

					double* old0 = Nodes[p0].pt;
					double* old1 = Nodes[p1].pt;
					double* old2 = Nodes[p2].pt;

					double* v0 = (p0 == iNod) ? newpos : old0;
					double* v1 = (p1 == iNod) ? newpos : old1;
					double* v2 = (p2 == iNod) ? newpos : old2;

					double e01[3] = {
						v1[0] - v0[0],
						v1[1] - v0[1],
						v1[2] - v0[2]
					};

					double e02[3] = {
						v2[0] - v0[0],
						v2[1] - v0[1],
						v2[2] - v0[2]
					};

					double newNormal[3] = { 0.0, 0.0, 0.0 };
					cross(e01, e02, newNormal);

					double newNormalLen = lenvec(newNormal);
					if (newNormalLen <= 1e-30) {
						moveflag = false;
						break;
					}

					double cosAngle =
						dot(oldNormal[fi], newNormal) /
						(oldNormalLen[fi] * newNormalLen);

					if (cosAngle > 1.0) cosAngle = 1.0;
					if (cosAngle < -1.0) cosAngle = -1.0;

					if (cosAngle < 0.99) {
						moveflag = false;
						break;
					}
				}
			}
			if (moveflag) {
				break;
			}
			else {
				alpha /= 2.0;
				for (int j = 0; j < 3; j++) {
					newpos[j] = Nodes[iNod].pt[j] + alpha * d[j];
					if (periNod != -1) {
						pernewpos[j] = Nodes[periNod].pt[j] + alpha * d[j];
					}
				}
				iter++;
			}
		} // while (iter < 3)
		if (moveflag) {
			//update qual
			for (i = 0; i < n; i++) {
				if (Elems[sph[i]].q != -1) {
					Elems[sph[i]].q = q[i];
				}
			}

			if (periNod != -1) {
				for (i = 0; i < pern; i++) {
					if (Elems[persph[i]].q != -1) {
						Elems[persph[i]].q = perq[i];
					}
				}
			}

			//update point position
			for (int j = 0; j < 3; j++)
				Nodes[iNod].pt[j] = newpos[j];

			if (periNod != -1) {
				for (int j = 0; j < 3; j++)
					Nodes[periNod].pt[j] = pernewpos[j];
			}
			return 1;
		}
		else {
			return 0;
		}
	}
	else if (isFacetpnt(iNod)) {
		int i, m, a, b, c, d;
		double* verts[4];
		double newpos[3],pernewpos[3], target[3], dis[3];
		double alpha = 1.0;
		double minq = DBL_MAX;

		std::vector<int> sph,persph;
		std::set<int> surF;
		std::set<int> surNod;
		std::vector<double> q,perq;

		findSphere(iNod, sph);
		int n = (int)sph.size(),pern=-1;
		if (n == 0) return 0;

		q.resize(n);

		int periNod = -1;
		if (periodic_P.size() != 0) {
			if (periodic_P.find(iNod) != periodic_P.end()) {
				periNod = periodic_P[iNod][0];
			}
		}
		if (periNod != -1) {
			findSphere(periNod, persph);
			pern = (int)persph.size();
	
			perq.resize(pern);
		}


		// ------------------------------------------------------------
		// 1. Current worst quality in the local cavity
		// ------------------------------------------------------------
		for (i = 0; i < n; i++) {
			if (Elems[sph[i]].q >= 0) {
				minq = std::min(minq, Elems[sph[i]].q);
			}
		}

		if (periNod != -1) {
			for (i = 0; i < pern; i++) {
				if (Elems[persph[i]].q >= 0) {
					minq = std::min(minq, Elems[persph[i]].q);
				}
			}
		}


		// ------------------------------------------------------------
		// 2. Collect incident boundary triangles around iNod
		// ------------------------------------------------------------
		for (i = 0; i < n; i++) {
			int iElem = sph[i];
			if (isDelEle(iElem)) continue;

			for (m = 0; m < 4; m++) {
				if (Elems[iElem].form[m] == iNod) continue;

				DFC(m, a, b, c, d);

				b = Elems[iElem].form[b];
				c = Elems[iElem].form[c];
				d = Elems[iElem].form[d];

				if (auto* boundaryEntry = BndTri.find(b, c, d)) {
					const int boundaryIndex = *boundaryEntry;
					int iTri = boundaryIndex;
					if (iTri >= 0 && !isDelSurTri(iTri)) {
						surF.insert(iTri);
					}
				}
			}
		}

		if (surF.empty()) return 0;

		// ------------------------------------------------------------
		// 3. Collect surface one-ring neighboring nodes
		// ------------------------------------------------------------
		for (auto iTri : surF) {
			int p0 = SurTris[iTri].form[0];
			int p1 = SurTris[iTri].form[1];
			int p2 = SurTris[iTri].form[2];

			if (p0 != iNod) surNod.insert(p0);
			if (p1 != iNod) surNod.insert(p1);
			if (p2 != iNod) surNod.insert(p2);
		}

		if (surNod.size() < 2) return 0;

		// ------------------------------------------------------------
		// 4. Compute anisotropic weighted surface target
		// ------------------------------------------------------------
		target[0] = target[1] = target[2] = 0.0;
		double* p0 = Nodes[iNod].pt;
		double wsum = 0.0;
		double avgLen = 0.0;
		int avgCnt = 0;

		for (auto iTri : surF) {
			int fp0 = SurTris[iTri].form[0];
			int fp1 = SurTris[iTri].form[1];
			int fp2 = SurTris[iTri].form[2];

			double* v0 = Nodes[fp0].pt;
			double* v1 = Nodes[fp1].pt;
			double* v2 = Nodes[fp2].pt;

			double area = calArea(v0, v1, v2);
			if (area <= 1e-30) continue;

			double mm[6] = { 0.0 };
			for (int j = 0; j < 6; j++) {
				mm[j] = (AniSol[fp0][j] + AniSol[fp1][j] + AniSol[fp2][j]) / 3.0;
			}

			double det = mm[0] * (mm[3] * mm[5] - mm[4] * mm[4])
				- mm[1] * (mm[1] * mm[5] - mm[2] * mm[4])
				+ mm[2] * (mm[1] * mm[4] - mm[2] * mm[3]);
			if (det <= 1e-30) continue;

			double w = std::sqrt(det) * area;
			target[0] += w * (v0[0] + v1[0] + v2[0]) / 3.0;
			target[1] += w * (v0[1] + v1[1] + v2[1]) / 3.0;
			target[2] += w * (v0[2] + v1[2] + v2[2]) / 3.0;
			wsum += w;
		}

		for (auto pj : surNod) {
			double elen = distance(p0, Nodes[pj].pt);
			if (elen < 1e-30) continue;
			avgLen += elen;
			avgCnt++;
		}

		if (wsum <= 1e-30 || avgCnt == 0) return 0;

		target[0] /= wsum;
		target[1] /= wsum;
		target[2] /= wsum;
		avgLen /= (double)avgCnt;

		// ------------------------------------------------------------
		// 5. Project the anisotropic target onto the fine boundary mesh
		// ------------------------------------------------------------
		double projected[3] = { target[0], target[1], target[2] };
		project_boundary_point_to_fine_mesh(target, projected, avgLen);

		dis[0] = projected[0] - p0[0];
		dis[1] = projected[1] - p0[1];
		dis[2] = projected[2] - p0[2];

		double dlen = lenvec(dis);
		if (dlen < 1e-30) return 0;

		newpos[0] = p0[0] + alpha * dis[0];
		newpos[1] = p0[1] + alpha * dis[1];
		newpos[2] = p0[2] + alpha * dis[2];

		if (periNod != -1) {
			pernewpos[0] = Nodes[periNod].pt[0] + alpha * dis[0];
			pernewpos[1] = Nodes[periNod].pt[1] + alpha * dis[1];
			pernewpos[2] = Nodes[periNod].pt[2] + alpha * dis[2];
		}

		// ------------------------------------------------------------
		// 6. Quality-protected line search
		// ------------------------------------------------------------
		bool moveflag = true;
		int iter = 0;

		while (iter < 8) {
			moveflag = true;

			// --------------------------------------------------------
			// 7.1 Check boundary surface triangles do not flip
			// --------------------------------------------------------
			for (auto iTri : surF) {
				int p[3] = {
					SurTris[iTri].form[0],
					SurTris[iTri].form[1],
					SurTris[iTri].form[2]
				};

				double* old0 = Nodes[p[0]].pt;
				double* old1 = Nodes[p[1]].pt;
				double* old2 = Nodes[p[2]].pt;

				double* v0 = (p[0] == iNod) ? newpos : old0;
				double* v1 = (p[1] == iNod) ? newpos : old1;
				double* v2 = (p[2] == iNod) ? newpos : old2;

				// 1. Area preservation check
				double oldArea = calArea(old0, old1, old2);
				double newArea = calArea(v0, v1, v2);

				if (oldArea <= 1e-30 || newArea < 0.3 * oldArea) {
					moveflag = false;
					break;
				}

				// 2. Normal direction / flipping check
				double old_e01[3] = {
					old1[0] - old0[0],
					old1[1] - old0[1],
					old1[2] - old0[2]
				};

				double old_e02[3] = {
					old2[0] - old0[0],
					old2[1] - old0[1],
					old2[2] - old0[2]
				};

				double new_e01[3] = {
					v1[0] - v0[0],
					v1[1] - v0[1],
					v1[2] - v0[2]
				};

				double new_e02[3] = {
					v2[0] - v0[0],
					v2[1] - v0[1],
					v2[2] - v0[2]
				};

				double old_n[3] = { 0.0, 0.0, 0.0 };
				double new_n[3] = { 0.0, 0.0, 0.0 };

				cross(old_e01, old_e02, old_n);
				cross(new_e01, new_e02, new_n);

				double old_n_len = lenvec(old_n);
				double new_n_len = lenvec(new_n);

				if (old_n_len <= 1e-30 || new_n_len <= 1e-30) {
					moveflag = false;
					break;
				}

				double cosOldNew = dot(old_n, new_n) / (old_n_len * new_n_len);

				if (cosOldNew > 1.0) cosOldNew = 1.0;
				if (cosOldNew < -1.0) cosOldNew = -1.0;

				// cos(60 degrees) = 0.5.
				// cos (10) =0.98
				// This also prevents flipping because flipped triangles have cosOldNew < 0.
				if (cosOldNew < 0.98) {
					moveflag = false;
					break;
				}
			}

			// --------------------------------------------------------
			// 7.2 Check volume and tet quality
			// --------------------------------------------------------
			for (i = 0; i < n; i++) {
				if (Elems[sph[i]].q < 0) continue;

				for (m = 0; m < 4; m++) {
					int iElemNd = Elems[sph[i]].form[m];
					verts[m] = (iElemNd != iNod) ? Nodes[iElemNd].pt : newpos;
				}

				double AniMetric[6] = { 0.0 };

				getmm(Elems[sph[i]].form[0], Elems[sph[i]].form[1], Elems[sph[i]].form[2], Elems[sph[i]].form[3], AniMetric);

				q[i] = tetquality(verts[0], verts[1], verts[2], verts[3], AniMetric, improve_Metric);

				// Do not degrade the current local worst quality.
				if (q[i] < minq) {
					moveflag = false;
					break;
				}
			}
			if (moveflag && periNod != -1) {
				for (i = 0; i < pern; i++) {
					if (Elems[persph[i]].q < 0) continue;

					for (m = 0; m < 4; m++) {
						int iElemNd = Elems[persph[i]].form[m];
						verts[m] = (iElemNd != periNod) ? Nodes[iElemNd].pt : pernewpos;
					}

					double AniMetric[6] = { 0.0 };

					getmm(Elems[persph[i]].form[0], Elems[persph[i]].form[1], Elems[persph[i]].form[2], Elems[persph[i]].form[3], AniMetric);

					perq[i] = tetquality(verts[0], verts[1], verts[2], verts[3], AniMetric, improve_Metric);

					// Do not degrade the current local worst quality.
					if (perq[i] < minq) {
						moveflag = false;
						break;
					}
				}
			}

			if (moveflag) break;

			alpha *= 0.5;

			newpos[0] = p0[0] + alpha * dis[0];
			newpos[1] = p0[1] + alpha * dis[1];
			newpos[2] = p0[2] + alpha * dis[2];
			if (periNod != -1) {
				pernewpos[0] = Nodes[periNod].pt[0] + alpha * dis[0];
				pernewpos[1] = Nodes[periNod].pt[1] + alpha * dis[1];
				pernewpos[2] = Nodes[periNod].pt[2] + alpha * dis[2];
			}

			iter++;
		}

		if (!moveflag) return 0;

		// ------------------------------------------------------------
		// 8. Require at least one local element to improve
		// ------------------------------------------------------------
		bool improve = false;

		for (i = 0; i < n; i++) {
			if (Elems[sph[i]].q >= 0 && q[i] > Elems[sph[i]].q + 1e-14) {
				improve = true;
				break;
			}
		}

		if (periNod != -1) {
			for (i = 0; i < pern; i++) {
				if (Elems[persph[i]].q >= 0 && perq[i] > Elems[persph[i]].q + 1e-14) {
					improve = true;
					break;
				}
			}

		}

		if (!improve) return 0;

		// ------------------------------------------------------------
		// 9. Update qualities and point position
		// ------------------------------------------------------------
		for (i = 0; i < n; i++) {
			if (Elems[sph[i]].q != -1) {
				Elems[sph[i]].q = q[i];
			}
		}

		Nodes[iNod].pt[0] = newpos[0];
		Nodes[iNod].pt[1] = newpos[1];
		Nodes[iNod].pt[2] = newpos[2];

		if (periNod != -1) {
			for (i = 0; i < pern; i++) {
				if (Elems[persph[i]].q != -1) {
					Elems[persph[i]].q = perq[i];
				}
			}

			Nodes[periNod].pt[0] = pernewpos[0];
			Nodes[periNod].pt[1] = pernewpos[1];
			Nodes[periNod].pt[2] = pernewpos[2];
		}
		return 1;
	}
	return 0;
}

void DT::Smooth_size_ani(Mesh& mesh, std::vector<std::array<double, 6>>& anisol, std::vector<int> lockFactes, std::vector<int> lockVertex) {
	AniSol = anisol;
	return;
}

namespace {

	// A tiny edge may join two feature vertices created by a narrow surface strip.
	// Bound any geometric relaxation by both its own length and the local shell
	// scale. Locked vertices, normal changes and positive volumes remain checked.
	double shortBoundaryCollapseTolerance(DT& mesh, int pa, int pb, const std::vector<int>& shell) {
		if (!mesh.improve_step || !mesh.modifyBnd || !mesh.isbndpnt(pa) || !mesh.isbndpnt(pb)) return 0;
		double longestSquared = 0;
		for (int t : shell) {
			if (mesh.ishulltet(t) || mesh.isvirtualtet(t)) continue;
			for (int e = 0; e < 6; ++e)
				longestSquared = std::max(longestSquared, mesh.distance2(
					mesh.Nodes[mesh.Elems[t].form[Egid[e][0]]].pt,
					mesh.Nodes[mesh.Elems[t].form[Egid[e][1]]].pt));
		}
		const double edgeSquared = mesh.distance2(mesh.Nodes[pa].pt, mesh.Nodes[pb].pt);
		if (!(longestSquared > 0) || !std::isfinite(longestSquared) ||
			!(edgeSquared < longestSquared * topologyShortEdgeRatio * topologyShortEdgeRatio)) return 0;
		return std::min(std::sqrt(edgeSquared), 1e-3 * std::sqrt(longestSquared));
	}
	// The common vertex links must equal the edge link. Checking only opposing
	// tetrahedra misses shared vertices/edges and can join separate fans.
	bool hasValidCollapseLink(DT& mesh, int a, int b, const std::vector<int>& starA,
		const std::vector<int>& starB, const std::vector<int>& shell) {
		std::set<int> verticesA, edgeVertices;
		std::set<std::array<int, 2>> edgesA, edgeEdges;
		std::set<std::array<int, 3>> facesA;
		for (int t : shell) {
			std::array<int, 2> opposite;
			int count = 0;
			for (int n : mesh.Elems[t].form) if (n != a && n != b) {
				if (count == 2) return false;
				opposite[count++] = n;
				edgeVertices.insert(n);
			}
			if (count != 2) return false;
			std::sort(opposite.begin(), opposite.end());
			edgeEdges.insert(opposite);
		}
		size_t incident = 0;
		for (int t : starA) {
			if (mesh.isNod_in_Tet(b, t) >= 0) ++incident;
			std::array<int, 3> link;
			int count = 0;
			for (int n : mesh.Elems[t].form) if (n != a && n != b) link[count++] = n;
			std::sort(link.begin(), link.begin() + count);
			for (int i = 0; i < count; ++i) {
				verticesA.insert(link[i]);
				for (int j = i + 1; j < count; ++j) edgesA.insert({ link[i], link[j] });
			}
			if (count == 3) facesA.insert(link);
		}
		if (incident != shell.size()) return false;
		for (int t : starB) {
			std::array<int, 3> link;
			int count = 0;
			for (int n : mesh.Elems[t].form) if (n != a && n != b) link[count++] = n;
			std::sort(link.begin(), link.begin() + count);
			for (int i = 0; i < count; ++i) {
				if (verticesA.count(link[i]) && !edgeVertices.count(link[i])) return false;
				for (int j = i + 1; j < count; ++j) {
					const std::array<int, 2> edge = { link[i], link[j] };
					if (edgesA.count(edge) && !edgeEdges.count(edge)) return false;
				}
			}
			if (count == 3 && facesA.count(link)) return false;
		}
		// Internal material interfaces are also part of the surface complex.
		// Its link condition prevents duplicate surface edges/triangles after redirecting a.
		if (mesh.isbndpnt(a) && mesh.isbndpnt(b)) {
			const auto* entry = mesh.BndEdg.find(a, b);
			if (!entry) return false;
			std::set<int> surfaceEdgeVertices, surfaceVerticesA;
			std::set<std::array<int, 2>> surfaceEdgesA;
			for (int f : mesh.SurEdgs[*entry].face) {
				for (int n : mesh.SurTris[f].form) if (n != a && n != b) surfaceEdgeVertices.insert(n);
			}
			std::unordered_set<int> faces;
			mesh.findSphere_tri(a, faces);
			for (int f : faces) {
				std::array<int, 2> link;
				int count = 0;
				for (int n : mesh.SurTris[f].form) if (n != a && n != b) {
					if (count == 2) return false;
					link[count++] = n;
					surfaceVerticesA.insert(n);
				}
				if (count == 2) { std::sort(link.begin(), link.end()); surfaceEdgesA.insert(link); }
			}
			mesh.findSphere_tri(b, faces);
			for (int f : faces) {
				std::array<int, 2> link;
				int count = 0;
				for (int n : mesh.SurTris[f].form) if (n != a && n != b) {
					if (count == 2) return false;
					link[count++] = n;
					if (surfaceVerticesA.count(n) && !surfaceEdgeVertices.count(n)) return false;
				}
				if (count == 2) {
					std::sort(link.begin(), link.end());
					if (surfaceEdgesA.count(link)) return false;
				}
			}
		}
		return true;
	}
}

namespace dt {
namespace {
void appendQuality(OptimizationQuality& result,const OptimizationQuality& cell) {
    result.valid &= cell.valid;
    result.count += cell.count;
    result.tinyAngle += cell.tinyAngle; result.tinyJacobian += cell.tinyJacobian;
    result.angleSum += cell.angleSum; result.jacobianSum += cell.jacobianSum;
    result.minAngle = std::min(result.minAngle,cell.minAngle);
    result.minJacobian = std::min(result.minJacobian,cell.minJacobian);
}
}
bool DT::collapsePointOnFace(int face, const double* target) {
    const int geo = SurTris[face].parent;
    Eigen::Vector3d origin, normal;
    double tolerance = 0;
    const auto r = rectangularFaces.find(geo);
    const auto p = planarFaces.find(geo);
    if (r != rectangularFaces.end()) {
        origin = Eigen::Vector3d(r->second.origin.data());
        normal = Eigen::Vector3d(r->second.along.data()).cross(Eigen::Vector3d(r->second.across.data()));
        tolerance = r->second.tolerance;
    } else if (p != planarFaces.end()) {
        origin = Eigen::Vector3d(p->second.origin.data());
        normal = Eigen::Vector3d(p->second.normal.data()); tolerance = p->second.tolerance;
    } else {
        const auto& v = SurTris[face].form;
        return pointOnBoundaryPlane(Nodes[v[0]].pt, Nodes[v[1]].pt, Nodes[v[2]].pt, target);
    }
    return std::abs((Eigen::Vector3d(target) - origin).dot(normal)) <= tolerance;
}

int DT::collapsePoorTetShortEdge(int tet, double angleDegrees, detail::QualityBudget* budget) {
    if (isDelEle(tet) || ishulltet(tet) || isvirtualtet(tet)) return 0;
    // Reserve contraction for geometrically poor seeds; other candidates
    // continue through the existing flips, remeshing and insertion chain.
    const auto& points = Elems[tet].form;
    const bool skew = improve_Metric == VOLUME_SKEWNESS_METRIC;
    if (!skew && !needsTopologyRepair(tet, qualityCollapseSeedAngle) &&
        !(ScaledJacobian(Nodes[points[0]].pt, Nodes[points[1]].pt,
            Nodes[points[2]].pt, Nodes[points[3]].pt) < qualityCollapseSeedJacobian)) return 0;
    const std::array<int,4> seed = {{Elems[tet].form[0],Elems[tet].form[1],Elems[tet].form[2],Elems[tet].form[3]}};
    struct Edge { int a, b; double length; };
    std::vector<Edge> edges;
    double longest = 0;
    for (int a = 0; a < 4; ++a) for (int b = a + 1; b < 4; ++b) {
        const double length = distance(Nodes[seed[a]].pt, Nodes[seed[b]].pt);
        edges.push_back({a,b,length}); longest = std::max(longest,length);
    }
    std::stable_sort(edges.begin(),edges.end(),[](const Edge& a,const Edge& b){return a.length < b.length;});
    for (const auto& edge : edges) {
        // In quality-only mode preview all interior collapse directions;
        // geometry and the full changed star decide which are admissible.
        if (!(edge.length > 0 && (skew || edge.length < qualityCollapseShortEdgeRatio * longest))) break;
        for (int direction = 0; direction < 2; ++direction) {
            const int ia = direction ? edge.b : edge.a, ib = direction ? edge.a : edge.b;
            const int remove = seed[ia], keep = seed[ib];
            if (refinementProtectedPoints.count(remove)) continue;
            const int level = collapsePointLevel(remove), keepLevel = collapsePointLevel(keep);
            // Keep ridges/corners fixed. A facet point may merge into its own
            // ridge/corner; an interior point may merge into a boundary point.
            if ((skew && (isbndpnt(remove) || skewProtectedNodes.count(remove))) || ((improve_Metric == 8 || skew) && level != 0) || level > 1 || level > keepLevel || lockV.count(remove) ||
                periodic_P.count(remove) || periodic_P.count(keep) || (isbndpnt(remove) && !modifyBnd)) continue;
            std::unordered_set<int> faces;
            if (level) findSphere_tri(remove,faces);
            bool locked = false;
            int geo = -1;
            for (int face : faces) {
                if (isDelSurTri(face)) continue;
                if (lockF.count(face) || (geo != -1 && SurTris[face].parent != geo)) locked = true;
                geo = SurTris[face].parent;
                for (int k = 0; k < 3; ++k) {
                    const int* e = BndEdg.find(SurTris[face].form[k],SurTris[face].form[(k+1)%3]);
                    if (e && lockE.count(*e)) locked = true;
                }
            }
            if (locked) continue;
            const int* boundary = level ? BndEdg.find(remove,keep) : nullptr;
            if (level && !boundary) continue;
            if (level) {
                std::unordered_set<int> targetFaces;findSphere_tri(keep,targetFaces);
                bool sameFace=false,otherFace=false;
                for(int f:targetFaces)if(!isDelSurTri(f)){
                    sameFace |= SurTris[f].parent==geo;otherFace |= SurTris[f].parent!=geo;
                }
                if(!sameFace || (keepLevel==1 && (otherFace || SurEdgs[*boundary].constrain>0))) continue;
            }
            std::vector<int> starA,starB;
            findSphere(remove,starA);
            if (skew) {
                // Only an interior vertex may disappear. Check every surviving
                // cell of its star before committing the directional collapse.
                bool valid = true;
                double oldMin = 1, newMin = 1;
                for (int cell : starA) {
                    if (ishulltet(cell) || isvirtualtet(cell) || Elems[cell].geo != Elems[tet].geo) {
                        valid = false;
                        break;
                    }
                    oldMin = std::min(oldMin,Elems[cell].q);
                    if (isNod_in_Tet(keep,cell) >= 0) continue;
                    double* p[4];
                    for (int k=0;k<4;++k) {
                        const int n = Elems[cell].form[k];
                        p[k] = Nodes[n == remove ? keep : n].pt;
                    }
                    const double q = volumeSkewQuality(p[0],p[1],p[2],p[3]);
                    // The seed disappears. Preserve every good neighbor and
                    // compare the worst quality over the full changed star.
                    newMin = std::min(newMin,q);
                    if (!(q>0) || (exceedsSkewnessLimit(q) && !exceedsSkewnessLimit(Elems[cell].q))) {
                        valid = false;
                        break;
                    }
                }
                if (valid && newMin >= oldMin && destroyShortEdge(tet,ia,ib,1e-14)) {
                    ++qualityEdgeCollapses;
                    return 1;
                }
                continue;
            }
            findSphere(keep,starB);
            std::set<int> cavity(starA.begin(),starA.end()); cavity.insert(starB.begin(),starB.end());
            OptimizationQuality oldQuality,newQuality;
            OptimizationQuality oldChanged,newChanged;
            size_t oldBad = 0,newBad = 0;
            detail::QualityTotals budgetBefore, budgetAfter;
            for (int cell : cavity) {
                if (isDelEle(cell) || ishulltet(cell) || isvirtualtet(cell)) continue;
                const auto& f = Elems[cell].form;
                OptimizationQuality before;
                addOptimizationQuality(*this,before,Nodes[f[0]].pt,Nodes[f[1]].pt,Nodes[f[2]].pt,Nodes[f[3]].pt);
                appendQuality(oldQuality,before);
                if (budget) budget->add(*this,budgetBefore,Nodes[f[0]].pt,Nodes[f[1]].pt,Nodes[f[2]].pt,Nodes[f[3]].pt);
                oldBad += before.minAngle < angleDegrees || before.minJacobian < 1e-4;
                const bool changed = isNod_in_Tet(remove,cell) >= 0;
                if (changed) appendQuality(oldChanged,before);
                if (isNod_in_Tet(remove,cell) >= 0 && isNod_in_Tet(keep,cell) >= 0) continue;
                const double* p[4]; for (int k=0;k<4;++k) p[k]=Nodes[f[k] == remove ? keep : f[k]].pt;
                OptimizationQuality after;
                addOptimizationQuality(*this,after,p[0],p[1],p[2],p[3]);
                appendQuality(newQuality,after);
                if (budget) budget->add(*this,budgetAfter,p[0],p[1],p[2],p[3]);
                if (changed) appendQuality(newChanged,after);
                newBad += after.minAngle < angleDegrees || after.minJacobian < 1e-4;
            }
            if (!oldQuality.valid || !oldChanged.valid || !newQuality.valid || !newQuality.count ||
                newQuality.minAngle + 1e-10 < oldQuality.minAngle ||
                newQuality.minJacobian + 1e-14 < oldQuality.minJacobian ||
                !newChanged.valid || !newChanged.count ||
                !(newChanged.minJacobian > oldChanged.minJacobian * (1+1e-6)) ||
                newBad > oldBad) continue;
            double oldSurface = 180,newSurface = 180;
            for (int face : faces) {
                if (isDelSurTri(face)) continue;
                const auto& f = SurTris[face].form;
                std::vector<double> angles;
                oldSurface = std::min(oldSurface,calculateTriangleAngles(Nodes[f[0]].pt,Nodes[f[1]].pt,Nodes[f[2]].pt,angles));
                if (std::find(std::begin(f),std::end(f),keep) != std::end(f)) continue;
                const double* p[3]; for(int k=0;k<3;++k) p[k]=Nodes[f[k] == remove ? keep : f[k]].pt;
                newSurface = std::min(newSurface,calculateTriangleAngles(p[0],p[1],p[2],angles));
            }
            if (newSurface + 1e-10 < std::min(oldSurface,angleDegrees)) continue;
            if (budget && newSurface + std::min(1e-10,oldSurface*1e-10) < oldSurface) continue;
            // Existing directional validation checks link, volume, sizes and
            // geometry. Surface collapse must also maintain surface hash tables.
            if (budget && !budget->accepts(budgetBefore,budgetAfter)) continue;
            if (improve_Metric == 8) {
                std::vector<int> oldCells;
                std::vector<std::array<int,4>> replacement;
                for (int cell : cavity) {
                    if (isDelEle(cell) || ishulltet(cell) || isvirtualtet(cell)) continue;
                    oldCells.push_back(cell);
                    if (isNod_in_Tet(remove,cell)>=0 && isNod_in_Tet(keep,cell)>=0) continue;
                    const auto& f=Elems[cell].form;
                    replacement.push_back({{f[0]==remove?keep:f[0],f[1]==remove?keep:f[1],
                        f[2]==remove?keep:f[2],f[3]==remove?keep:f[3]}});
                }
                if (!acceptOrthogonalPatch(oldCells,replacement)) continue;
            }
            const int result = boundary ? collapseEdg(*boundary,remove,keep) : destroyShortEdge(tet,ia,ib,1e-14);
            if (result) {
                if (budget) budget->commit(budgetBefore,budgetAfter);
                ++qualityEdgeCollapses;
                if (!budget && infolevel > 1) meshLogger->debug("Quality short-edge collapse: delete={} keep={} geometry={} angle={:.8g}->{:.8g} jacobian={:.8g}->{:.8g}",
                    remove,keep,geo,oldQuality.minAngle,newQuality.minAngle,oldQuality.minJacobian,newQuality.minJacobian);
                return 1;
            }
        }
    }
    return 0;
}
}
