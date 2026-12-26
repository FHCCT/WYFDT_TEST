#include "dt.h"
#include "spdlog/sinks/null_sink.h"

namespace dt {
namespace {
using Face = std::array<int, 3>;
Face faceKey(const int* v, int opposite) {
    Face key; int k = 0;
    for (int i = 0; i < 4; ++i) if (i != opposite) key[k++] = v[i];
    std::sort(key.begin(), key.end());
    return key;
}
struct PatchBoundary { int cell, face, outside, outsideFace; };
struct PatchFace { int cell = -1, face = -1, count = 0; };

// All allocation and validation precede the first edit to the host mesh.
bool replacePatch(DT& host, const std::vector<int>& cells, Mesh& mesh,
    const std::vector<int>& toGlobal, const std::map<Face, PatchBoundary>& boundary,
    const OptimizationQuality& before, const DT::TopologyCandidate& seed, detail::QualityBudget* budget) {
    if (mesh.V.size() != toGlobal.size() || mesh.T.empty() || mesh.T.size() > cells.size() * 2)
        return false;
    // outMesh may compact/reorder points. Match coordinates, never assume that
    // a returned point number is the original local number.
    std::map<std::array<double, 3>, int> coordinates;
    for (int n : toGlobal)
        if (!coordinates.emplace(std::array<double,3>{{host.Nodes[n].pt[0],
            host.Nodes[n].pt[1], host.Nodes[n].pt[2]}}, n).second) return false;
    std::vector<int> returned;
    std::set<int> matched, used;
    for (const auto& point : mesh.V) {
        const auto it = coordinates.find(point);
        if (it == coordinates.end() || it->first != point || !matched.insert(it->second).second) return false;
        returned.push_back(it->second);
    }
    std::vector<Elem> replacement;
    replacement.reserve(mesh.T.size());
    std::map<Face, PatchFace> faces;
    std::set<std::array<int,4>> uniqueCells;
    auto seedKey = seed.form; std::sort(seedKey.begin(), seedKey.end());
    OptimizationQuality after;
    detail::QualityTotals budgetBefore, budgetAfter;
    if (budget) budgetBefore = budget->cells(host,cells);
    long double oldVolume = 0, newVolume = 0;
    for (int t : cells) oldVolume += host.calVolume(t);
    for (const auto& cell : mesh.T) {
        std::array<int,4> v;
        for (int i = 0; i < 4; ++i) {
            if (cell[i] < 0 || cell[i] >= static_cast<int>(returned.size())) return false;
            v[i] = returned[cell[i]]; used.insert(v[i]);
        }
        auto key = v; std::sort(key.begin(), key.end());
        if (std::adjacent_find(key.begin(),key.end()) != key.end() || (key == seedKey && host.improve_Metric != 8) ||
            !uniqueCells.insert(key).second) return false;
        double *a = host.Nodes[v[0]].pt, *b = host.Nodes[v[1]].pt,
            *c = host.Nodes[v[2]].pt, *d = host.Nodes[v[3]].pt;
        const double volume = GEOM_FUNC::orient3d(a,b,d,c);
        if (!std::isfinite(volume) || !(volume > std::max(0.0,host.minVolume_bw))) return false;
        newVolume += volume;
        addOptimizationQuality(host,after,a,b,c,d);
        if (budget) budget->add(host,budgetAfter,a,b,c,d);
        Elem element(v[0],v[1],v[2],v[3]); element.geo = host.Elems[seed.tet].geo;
        element.q = host.tetquality(a,b,c,d,nullptr,host.improve_Metric);
        if (!(element.q > 0) || !std::isfinite(element.q)) return false;
        const int local = static_cast<int>(replacement.size());
        for (int f = 0; f < 4; ++f) {
            auto& entry = faces[faceKey(v.data(),f)];
            if (++entry.count > 2) return false;
            if (entry.count == 1) { entry.cell = local; entry.face = f; }
            else {
                // Opposite vertices must lie on opposite sides of this face.
                const auto& other = replacement[entry.cell];
                const Face triangle = faceKey(v.data(),f);
                const double x = GEOM_FUNC::orient3d(host.Nodes[triangle[0]].pt,
                    host.Nodes[triangle[1]].pt,host.Nodes[triangle[2]].pt,host.Nodes[v[f]].pt);
                const double y = GEOM_FUNC::orient3d(host.Nodes[triangle[0]].pt,
                    host.Nodes[triangle[1]].pt,host.Nodes[triangle[2]].pt,host.Nodes[other.form[entry.face]].pt);
                if (!((x < 0 && y > 0) || (x > 0 && y < 0))) return false;
                element.neig[f] = (static_cast<int32_t>(entry.cell) << 2) | entry.face;
                replacement[entry.cell].neig[entry.face] = (static_cast<int32_t>(local) << 2) | f;
            }
        }
        replacement.push_back(element);
    }
    if (used != matched || !after.valid || !after.count ||
        std::abs(newVolume-oldVolume) > 1e-10L * std::max(oldVolume,1e-30L)) return false;
    if (!budget && host.infolevel > 1) host.meshLogger->debug(
        "Local remesh quality: minA={:.6g}->{:.6g} minSJ={:.6g}->{:.6g} meanA={:.6g}->{:.6g} meanSJ={:.6g}->{:.6g}",
        before.minAngle,after.minAngle,before.minJacobian,after.minJacobian,
        before.meanAngle(),after.meanAngle(),before.meanJacobian(),after.meanJacobian());
    // Accept by the cavity's actual worst angle and scaled Jacobian: neither
    // may decrease and at least one must improve by more than one percent.
    // Local means/counts are diagnostics, not a veto on worst-cell repair.
    // Near zero, an absolute tolerance must not mask a large relative loss.
    const double angleTolerance = std::min(1e-10,before.minAngle*1e-10);
    const double jacobianTolerance = std::min(1e-12,before.minJacobian*1e-10);
    if (after.minAngle + angleTolerance < (host.improve_Metric==8 ? std::min(before.minAngle,1.0) : before.minAngle) ||
        after.minJacobian + jacobianTolerance < (host.improve_Metric==8 ? std::min(before.minJacobian,.001) : before.minJacobian) ||
        (host.improve_Metric != 8 && !(after.minAngle > before.minAngle * 1.01 + 1e-10 ||
          after.minJacobian > before.minJacobian * 1.01 + 1e-12))) return false;
    size_t exterior = 0;
    for (const auto& item : faces) if (item.second.count == 1) {
        ++exterior;
        const auto it = boundary.find(item.first);
        if (it == boundary.end()) return false;
        const auto& b = it->second;
        if (b.outside < 0 || b.outside >= static_cast<int>(host.Elems.size()) ||
            host.isDelEle(b.outside) || host.getNeig(b.outside,b.outsideFace) != b.cell ||
            host.getNeigOrd(b.outside,b.outsideFace) != b.face) return false;
        const Face& triangle = item.first;
        const double oldSide = GEOM_FUNC::orient3d(host.Nodes[triangle[0]].pt,
            host.Nodes[triangle[1]].pt,host.Nodes[triangle[2]].pt,
            host.Nodes[host.Elems[b.cell].form[b.face]].pt);
        const double newSide = GEOM_FUNC::orient3d(host.Nodes[triangle[0]].pt,
            host.Nodes[triangle[1]].pt,host.Nodes[triangle[2]].pt,
            host.Nodes[replacement[item.second.cell].form[item.second.face]].pt);
        if (!((oldSide < 0 && newSide < 0) || (oldSide > 0 && newSide > 0))) return false;
    }
    if (exterior != boundary.size() || !host.topologyCandidateCurrent(seed)) return false;
    if (host.improve_Metric == 8) {
        std::vector<std::array<int,4>> proposed;
        for (const auto& e : replacement) proposed.push_back({{e.form[0],e.form[1],e.form[2],e.form[3]}});
        if (!host.acceptOrthogonalPatch(cells,proposed)) return false;
    }

    if (budget && !budget->accepts(budgetBefore,budgetAfter)) return false;

    const size_t count = replacement.size(), originalSize = host.Elems.size();
    const size_t extra = count > cells.size() ? count-cells.size() : 0;
    std::vector<int> slots(count);
    for (size_t i = 0; i < count; ++i)
        slots[i] = i < cells.size() ? cells[i] : static_cast<int>(originalSize+i-cells.size());
    // Prepare the free list too: queue growth must not throw mid-commit.
    auto freeCells = host.Evacancy;
    for (size_t i = count; i < cells.size(); ++i) freeCells.push(cells[i]);
    const int region = host.Elems[seed.tet].geo;
    auto regionCount = host.GeoNum.find(region);
    if (host.QuantityControl && regionCount == host.GeoNum.end()) return false;
    host.Elems.reserve(originalSize+extra);
    for (size_t i = 0; i < extra; ++i) host.addElem(false);
    for (auto& element : replacement) for (int f = 0; f < 4; ++f)
        if (element.neig[f] >= 0)
            element.neig[f] = (static_cast<int32_t>(slots[element.neig[f] >> 2]) << 2) | (element.neig[f] & 3);
    for (const auto& item : faces) if (item.second.count == 1) {
        const auto& b = boundary.at(item.first);
        auto& element = replacement[item.second.cell];
        element.neig[item.second.face] = (static_cast<int32_t>(b.outside) << 2) | b.outsideFace;
    }
    for (size_t i = 0; i < count; ++i) {
        host.Elems[slots[i]] = replacement[i];
        for (int n : replacement[i].form) host.Nodes[n].tet = slots[i];
    }
    for (const auto& item : faces) if (item.second.count == 1) {
        const auto& b = boundary.at(item.first);
        host.Elems[b.outside].neig[b.outsideFace] =
            (static_cast<int32_t>(slots[item.second.cell]) << 2) | item.second.face;
    }
    for (size_t i = count; i < cells.size(); ++i) {
        auto& e = host.Elems[cells[i]];
        std::fill(e.form,e.form+4,-1); std::fill(e.neig,e.neig+4,int32_t(-1));
        e.info = -1; e.geo = -1; e.q = -1;
    }
    host.Evacancy.swap(freeCells);
    if (host.improve_Metric == 8) for (int cell : slots) host.updateQuality(cell);
    if (budget) budget->commit(budgetBefore,budgetAfter);
    if (host.QuantityControl) regionCount->second += static_cast<int>(count)-static_cast<int>(cells.size());
    for (int n : toGlobal) if (n < static_cast<int>(host.susIdleStates.size()))
        host.susIdleStates[n] = DT::SusIdleState{};
    if (!budget && host.infolevel > 1) host.meshLogger->debug(
        "Local remesh: cells={}->{} minAngle={:.6g}->{:.6g} minSJ={:.6g}->{:.6g}",
        cells.size(),count,before.minAngle,after.minAngle,before.minJacobian,after.minJacobian);
    return true;
}
}

int DT::remeshTopologyPatch(int tet, detail::QualityBudget* budget) {
    if (omp_in_parallel())
        throw std::logic_error("Local remeshing must run outside a parallel region");
    if (!improve_step || !AniSol.empty() || topologyRemeshTrialBudget == 0 || tet < 0 ||
        tet >= static_cast<int>(Elems.size()) || isDelEle(tet) || ishulltet(tet) ||
        isvirtualtet(tet)) return 0;
    --topologyRemeshTrialBudget;
    const auto seed = topologyCandidate(tet);
    const int region = Elems[tet].geo;
    constexpr size_t maxCells = 192, maxNodes = 112;
    std::unique_ptr<DT> trial;
    std::set<std::vector<int>> tried;
    auto physical = [&](int t) {
        return t >= 0 && t < static_cast<int>(Elems.size()) && !isDelEle(t) &&
            !ishulltet(t) && !isvirtualtet(t) && Elems[t].geo == region;
    };
    auto canAdd = [&](int t, const std::set<int>& included) {
        if (!physical(t) || included.count(t)) return false;
        for (int f = 0; f < 4; ++f) {
            const Face face = faceKey(Elems[t].form,f);
            if (included.count(getNeig(t,f)) && isBndTri(face[0],face[1],face[2])) return false;
        }
        return true;
    };
    auto expand = [&](std::vector<int>& cells, std::set<int>& included,
                      const std::set<int>* allowed) {
        const size_t original = cells.size();
        for (size_t i = 0; i < original; ++i) {
            const int t = cells[i];
            for (int f = 0; f < 4; ++f) {
                const Face face = faceKey(Elems[t].form,f);
                if (isBndTri(face[0],face[1],face[2])) continue;
                const int n = getNeig(t,f);
                if (cells.size() >= maxCells || (allowed && !allowed->count(n)) || !canAdd(n,included)) continue;
                included.insert(n); cells.push_back(n);
            }
        }
        return cells.size() > original;
    };
    auto attempt = [&](const std::vector<int>& cells, const std::set<int>& included) {
        auto signature = cells; std::sort(signature.begin(),signature.end());
        if (!tried.insert(signature).second) return false;
        Mesh mesh;
        std::map<int,int> local;
        std::vector<int> toGlobal;
        for (int t : cells) for (int n : Elems[t].form)
            if (local.emplace(n,static_cast<int>(toGlobal.size())).second) {
                toGlobal.push_back(n);
                mesh.V.push_back({{Nodes[n].pt[0],Nodes[n].pt[1],Nodes[n].pt[2]}});
            }
        if (toGlobal.size() > maxNodes) return false;
        std::map<Face,PatchBoundary> boundary;
        for (int t : cells) for (int f = 0; f < 4; ++f) {
            const Face face = faceKey(Elems[t].form,f);
            if (included.count(getNeig(t,f))) {
                if (isBndTri(face[0],face[1],face[2])) return false;
                continue;
            }
            if (!boundary.emplace(face,PatchBoundary{t,f,getNeig(t,f),getNeigOrd(t,f)}).second) return false;
            int ia,ib,ic,id; DNC(f,ia,ib,ic,id);
            mesh.F.push_back({{local[Elems[t].form[ib]],local[Elems[t].form[ic]],
                local[Elems[t].form[id]],static_cast<int>(mesh.F.size())}});
        }
        const auto before = measureOptimizationQuality(*this,&cells);
        if (!before.valid || boundary.empty()) return false;
        std::map<std::array<int,2>,int> edgeUses;
        for (const auto& entry : boundary) for (int k = 0; k < 3; ++k) {
            std::array<int,2> edge{{entry.first[k],entry.first[(k+1)%3]}};
            std::sort(edge.begin(),edge.end()); ++edgeUses[edge];
        }
        for (const auto& edge : edgeUses) if (edge.second != 2) return false;
        if (!trial) {
            trial.reset(new DT());
            trial->meshLogger = std::make_shared<spdlog::logger>("local_remesh_trial",
                std::make_shared<spdlog::sinks::null_sink_mt>());
        }
        // Under a quality ledger, try deep flips privately before regenerating
        // this same constrained patch. Export may compact points; replacePatch
        // always matches actual host coordinates and validates the whole cavity.
        if (budget || improve_Metric == 8) {
            try {
                Mesh flipMesh = mesh;
                for (int cell : cells) {
                    const auto& v = Elems[cell].form;
                    flipMesh.T.push_back({{local[v[0]],local[v[1]],local[v[2]],local[v[3]],1}});
                }
                Args flipArgs; flipArgs.infolevel=0; flipArgs.outlogfile=0; flipArgs.nthread=1; flipArgs.optlevel=1;
                if (trial->dt_init(flipMesh,flipArgs)) {
                    trial->buildTetInfo(flipMesh,flipArgs); trial->improve_init(flipArgs);
                    trial->modifyBnd=false; trial->improve_Metric=improve_Metric;
                    trial->optflipdeep=improve_Metric == 8 ? 4 : 2; trial->prepareQuality();
                    int localSeed=0;
                    if (trial->removebadtet(localSeed,-1)==1) {
                        trial->RemoveTet(flipArgs); trial->outMesh(flipMesh,flipArgs);
                        if (replacePatch(*this,cells,flipMesh,toGlobal,boundary,before,seed,budget)) return true;
                    }
                }
            } catch (const std::bad_alloc&) { throw; }
            catch (...) { trial.reset(); }
            if (!trial) {
                trial.reset(new DT());
                trial->meshLogger = std::make_shared<spdlog::logger>("local_remesh_trial",
                    std::make_shared<spdlog::sinks::null_sink_mt>());
            }
        }
        Args args; args.infolevel = 0; args.refine = 0; args.optlevel = 0;
        args.nthread = 1; args.constrain = 1; args.outlogfile = 0;
        bool generated = false;
        try { generated = trial->tetrahedralize(mesh,args) != 0; }
        catch (const std::bad_alloc&) { throw; }
        catch (...) { trial.reset(); }
        if (!budget && infolevel > 1) meshLogger->debug(
            "Local remesh trial: cells={}->{} points={}->{} generated={}",
            cells.size(),mesh.T.size(),toGlobal.size(),mesh.V.size(),generated);
        if (generated && replacePatch(*this,cells,mesh,toGlobal,boundary,before,seed,budget)) return true;
        return false;
    };
    // Start with small edge stars; a whole face ball can dilute a repair
    // with unrelated cells. Each star stays in the seed's constrained sector.
    for (int edge = 0; edge < 6; ++edge) {
        const int a = seed.form[Egid[edge][0]], b = seed.form[Egid[edge][1]];
        std::vector<int> star; findSphere(a,star);
        std::set<int> allowed;
        for (int t : star) if (physical(t) &&
            std::find(Elems[t].form,Elems[t].form+4,b) != Elems[t].form+4)
            allowed.insert(t);
        std::vector<int> cells(1,tet); std::set<int> included{tet};
        while (expand(cells,included,&allowed)) {}
        if (attempt(cells,included)) return 1;
    }
    // If small stars fail, try face rings two through six with fixed limits.
    std::vector<int> cells(1,tet); std::set<int> included{tet};
    for (int ring = 1; ring <= 6; ++ring) {
        const bool grew = expand(cells,included,nullptr);
        if (ring > 1 && attempt(cells,included)) return 1;
        if (!grew || cells.size() >= maxCells) break;
    }
    return 0;
}

namespace {

template<class Array>
Array copyPatchArray(const Array& src) {
    Array dst;
    dst.reserve(src.size());
    for (size_t i = 0; i < src.size(); ++i) dst.push_back(src[i]);
    return dst;
}

struct SkewLocalSnapshot {
#ifdef MEMORY_POOL
    SmallVector<Node> nodes;
    SmallVector<Elem> elems;
#else
    std::vector<Node> nodes;
    std::vector<Elem> elems;
#endif
    std::queue<int> nVacancy;
    std::queue<int> eVacancy;
    std::queue<int> eVacancy0;
    std::unordered_map<int, int> geoNum;
    std::unordered_set<int> protectedNodes;
    DT::SkewQuality quality;
    bool valid = false;

    void capture(const DT& m, const DT::SkewQuality& q) {
        nodes = copyPatchArray(m.Nodes);
        elems = copyPatchArray(m.Elems);
        nVacancy = m.Nvacancy;
        eVacancy = m.Evacancy;
        eVacancy0 = m.Evacancy_thread[0];
        geoNum = m.GeoNum;
        protectedNodes = m.skewProtectedNodes;
        quality = q;
        valid = true;
    }
    void restore(DT& m) const {
        if (!valid) return;
        m.Nodes = copyPatchArray(nodes);
        m.Elems = copyPatchArray(elems);
        m.Nvacancy = nVacancy;
        m.Evacancy = eVacancy;
        m.Evacancy_thread[0] = eVacancy0;
        m.GeoNum = geoNum;
        m.skewProtectedNodes = protectedNodes;
        m.susIdleStates.clear();
    }
};

struct SkewPatchData {
    int region = -1;
    std::vector<int> cells;
    std::set<int> included;
    std::vector<int> toGlobal;
    std::map<int, int> localMap;
    std::vector<bool> localFixed;
    std::map<Face, PatchBoundary> boundary;
    Mesh mesh;
    DT::SkewQuality before;
    bool valid = false;
};

bool finalizeSkewPatch(DT& host, int region, const std::vector<int>& cells,
    const std::set<int>& included, size_t maxNodes, SkewPatchData& out) {
    out = SkewPatchData{};
    out.region = region;
    out.cells = cells;
    out.included = included;
    if (cells.empty()) return false;

    for (int t : cells) {
        for (int n : host.Elems[t].form) {
            if (out.localMap.emplace(n, static_cast<int>(out.toGlobal.size())).second) {
                out.toGlobal.push_back(n);
                out.mesh.V.push_back({{host.Nodes[n].pt[0], host.Nodes[n].pt[1], host.Nodes[n].pt[2]}});
            }
        }
    }
    if (out.toGlobal.size() > maxNodes) return false;

    std::set<int> onPatchBoundary;
    std::set<std::array<int, 2>> patchBoundaryEdges;
    for (int t : cells) {
        for (int f = 0; f < 4; ++f) {
            const Face face = faceKey(host.Elems[t].form, f);
            const int nb = host.getNeig(t, f);
            if (included.count(nb)) {
                if (host.isBndTri(face[0], face[1], face[2])) return false;
                continue;
            }
            if (!out.boundary.emplace(face, PatchBoundary{t, f, nb, host.getNeigOrd(t, f)}).second)
                return false;
            int ia, ib, ic, id;
            DNC(f, ia, ib, ic, id);
            const int vb = host.Elems[t].form[ib];
            const int vc = host.Elems[t].form[ic];
            const int vd = host.Elems[t].form[id];
            onPatchBoundary.insert(vb);
            onPatchBoundary.insert(vc);
            onPatchBoundary.insert(vd);
            for (int k = 0; k < 3; ++k) {
                std::array<int, 2> e{{face[k], face[(k + 1) % 3]}};
                if (e[0] > e[1]) std::swap(e[0], e[1]);
                patchBoundaryEdges.insert(e);
            }
            out.mesh.F.push_back({{out.localMap[vb], out.localMap[vc], out.localMap[vd],
                static_cast<int>(out.mesh.F.size())}});
        }
    }
    if (out.boundary.empty()) return false;

    // Boundary must be a closed 2-manifold (every edge shared by exactly 2 faces).
    std::map<std::array<int, 2>, int> edgeUses;
    for (const auto& entry : out.boundary) {
        for (int k = 0; k < 3; ++k) {
            std::array<int, 2> edge{{entry.first[k], entry.first[(k + 1) % 3]}};
            if (edge[0] > edge[1]) std::swap(edge[0], edge[1]);
            ++edgeUses[edge];
        }
    }
    for (const auto& edge : edgeUses)
        if (edge.second != 2) return false;

    // Never allow a constrained host boundary edge strictly inside the patch.
    for (int t : cells) {
        for (int e = 0; e < 6; ++e) {
            int a = host.Elems[t].form[Egid[e][0]];
            int b = host.Elems[t].form[Egid[e][1]];
            if (!host.isBndEdg(a, b)) continue;
            if (a > b) std::swap(a, b);
            if (!patchBoundaryEdges.count({{a, b}})) return false;
        }
    }

    // Build T and evaluate exact before quality from host coordinates.
    out.mesh.T.reserve(cells.size());
    for (int t : cells) {
        const auto& v = host.Elems[t].form;
        out.mesh.T.push_back({{out.localMap[v[0]], out.localMap[v[1]],
            out.localMap[v[2]], out.localMap[v[3]], 1}});
        const double q = DT::volumeSkewQuality(
            host.Nodes[v[0]].pt, host.Nodes[v[1]].pt,
            host.Nodes[v[2]].pt, host.Nodes[v[3]].pt);
        out.before.addQualityValue(q);
    }
    if (!out.before.valid || out.before.total == 0) return false;

    // Strictly classify fixed vs movable/collapsible host vertices.
    out.localFixed.assign(out.toGlobal.size(), true);
    std::vector<int> star;
    for (size_t i = 0; i < out.toGlobal.size(); ++i) {
        const int h = out.toGlobal[i];
        if (onPatchBoundary.count(h) || host.isbndpnt(h) || host.lockV.count(h) ||
            host.periodic_P.count(h) || h == host.ghost) continue;
        host.findSphere(h, star);
        bool allInside = !star.empty();
        for (int st : star) {
            if (!included.count(st)) { allInside = false; break; }
        }
        if (allInside) out.localFixed[i] = false;
    }
    out.valid = true;
    return true;
}

bool buildTrialDT(const DT& host, SkewPatchData& patch, DT& trial) {
    trial.meshLogger = std::make_shared<spdlog::logger>("skew_local_trial",
        std::make_shared<spdlog::sinks::null_sink_mt>());
    Mesh m = patch.mesh;
    Args args;
    args.infolevel = 0;
    args.outlogfile = 0;
    args.nthread = 1;
    args.optlevel = 99;
    args.constrain = 1;
    args.refine = 0;
    if (!trial.dt_init(m, args)) return false;
    trial.buildTetInfo(m, args);
    trial.improve_init(args);
    trial.improve_Metric = DT::VOLUME_SKEWNESS_METRIC;
    trial.modifyBnd = false;
    trial.minVolume_bw = host.minVolume_bw;
    trial.optflipdeep = 4;
    trial.topologyInteriorPointBudget = 16;
    trial.topologyInteriorCellBudget = 256;
    if (trial.Nodes.size() < patch.toGlobal.size()) return false;
    for (size_t i = 0; i < patch.toGlobal.size(); ++i) {
        const int h = patch.toGlobal[i];
        trial.Nodes[i].space = host.Nodes[h].space;
        if (patch.localFixed[i] || trial.isbndpnt(static_cast<int>(i)) ||
            trial.lockV.count(static_cast<int>(i))) {
            patch.localFixed[i] = true;
            trial.setbndpnt(static_cast<int>(i));
            trial.lockV.insert(static_cast<int>(i));
        }
        if (host.skewProtectedNodes.count(h))
            trial.skewProtectedNodes.insert(static_cast<int>(i));
    }
    trial.prepareQuality(0);
    return true;
}

DT::SkewQuality evaluateTrialSkew(const DT& trial) {
    DT::SkewQuality sq;
    for (int t = 0; t < static_cast<int>(trial.Elems.size()); ++t) {
        if (trial.Elems[t].info < 0 || trial.Elems[t].geo == DT::virtualID) continue;
        if (trial.ghost != -1 && (trial.Elems[t].form[0] == trial.ghost ||
            trial.Elems[t].form[1] == trial.ghost || trial.Elems[t].form[2] == trial.ghost ||
            trial.Elems[t].form[3] == trial.ghost)) continue;
        const auto& v = trial.Elems[t].form;
        const double vol = GEOM_FUNC::orient3d(
            const_cast<double*>(trial.Nodes[v[0]].pt), const_cast<double*>(trial.Nodes[v[1]].pt),
            const_cast<double*>(trial.Nodes[v[3]].pt), const_cast<double*>(trial.Nodes[v[2]].pt));
        if (!std::isfinite(vol) || !(vol > std::max(0.0, trial.minVolume_bw))) {
            sq.valid = false;
            return sq;
        }
        const double q = DT::volumeSkewQuality(
            const_cast<double*>(trial.Nodes[v[0]].pt),
            const_cast<double*>(trial.Nodes[v[1]].pt),
            const_cast<double*>(trial.Nodes[v[2]].pt),
            const_cast<double*>(trial.Nodes[v[3]].pt));
        sq.addQualityValue(q);
    }
    return sq;
}

void runLocalFlips(DT& trial, double skewTrigger) {
    std::vector<DT::TopologyCandidate> cands;
    for (int t = 0; t < static_cast<int>(trial.Elems.size()); ++t) {
        if (trial.isDelEle(t) || trial.isvirtualtet(t) || trial.ishulltet(t)) continue;
        if (1.0 - trial.Elems[t].q > skewTrigger)
            cands.push_back(trial.topologyCandidate(t));
    }
    std::stable_sort(cands.begin(), cands.end(), [&](const DT::TopologyCandidate& a, const DT::TopologyCandidate& b) {
        return trial.Elems[a.tet].q < trial.Elems[b.tet].q;
    });
    for (auto cand : cands) {
        if (!trial.topologyCandidateCurrent(cand)) continue;
        if (1.0 - trial.Elems[cand.tet].q <= skewTrigger) continue;
        int t = cand.tet;
        trial.removebadtet(t, -1);
    }
}

void runLocalSmooth(DT& trial, int priorityNode, bool relaxed) {
    trial.skewRelaxedLocal = relaxed;
    // Collect movable interior vertices sorted by worst incident tet quality.
    std::vector<std::pair<double, int>> movable;
    std::vector<double> nodeWorst(trial.Nodes.size(), 1.0);
    std::vector<unsigned char> nodeUsed(trial.Nodes.size(), 0);
    for (int t = 0; t < static_cast<int>(trial.Elems.size()); ++t) {
        if (trial.isDelEle(t) || trial.isvirtualtet(t) || trial.ishulltet(t)) continue;
        for (int v : trial.Elems[t].form) {
            if (v < 0 || v >= static_cast<int>(trial.Nodes.size()) || v == trial.ghost) continue;
            nodeUsed[v] = 1;
            nodeWorst[v] = std::min(nodeWorst[v], trial.Elems[t].q);
        }
    }
    if (priorityNode >= 0 && priorityNode < static_cast<int>(trial.Nodes.size()) &&
        nodeUsed[priorityNode] && !trial.isDelNod(priorityNode) &&
        !trial.isbndpnt(priorityNode) && !trial.lockV.count(priorityNode)) {
        trial.smoothInteriorPoint(priorityNode);
    }
    for (int n = 0; n < static_cast<int>(trial.Nodes.size()); ++n) {
        if (n == priorityNode || n == trial.ghost || !nodeUsed[n] ||
            trial.isDelNod(n) || trial.isbndpnt(n) || trial.lockV.count(n)) continue;
        if (!relaxed && !DT::exceedsSkewnessLimit(nodeWorst[n])) continue;
        if (relaxed && 1.0 - nodeWorst[n] <= 0.78) continue;
        movable.push_back({nodeWorst[n], n});
    }
    std::sort(movable.begin(), movable.end());
    for (const auto& entry : movable) {
        trial.smoothInteriorPoint(entry.second);
    }
    trial.skewRelaxedLocal = false;
}

template<class CollapseFn>
void runLocalCombinedOpt(DT& trial, int newNode, int localIters, const DT::SkewQuality& initialRef, CollapseFn&& collapseFn) {
    if (newNode >= 0) trial.skewProtectedNodes.insert(newNode);
    trial.prepareQuality(0);
    SkewLocalSnapshot best;
    const DT::SkewQuality startQ = evaluateTrialSkew(trial);
    if (startQ.valid) best.capture(trial, startQ);

    bool bestUpdated = false;
    auto recordBest = [&]() {
        const DT::SkewQuality q = evaluateTrialSkew(trial);
        if (!q.valid) return q;
        if (!best.valid || DT::isPreferredSkewCandidate(best.quality, q)) {
            best.capture(trial, q);
            bestUpdated = true;
        }
        return q;
    };

    // Immediate optimization of the newly inserted vertex + its local star.
    if (newNode >= 0) {
        runLocalSmooth(trial, newNode, true);
        runLocalFlips(trial, 0.85);
        runLocalSmooth(trial, newNode, true);
        const DT::SkewQuality q = recordBest();
        if (q.valid && q.nBad == 0 && DT::isBetterSkewQuality(initialRef, q)) {
            best.restore(trial);
            trial.prepareQuality(0);
            return;
        }
    }

    for (int iter = 0; iter < localIters; ++iter) {
        const bool isLast = (iter + 1 == localIters);
        // 1. Local flips
        runLocalFlips(trial, 0.82);
        // 2. Smooth all movable interior vertices (relaxed intermediate, strict final polish)
        runLocalSmooth(trial, newNode, true);
        // 3. Second local flips
        runLocalFlips(trial, 0.82);
        // 4. Optional local interior edge collapses on surviving bad tets (never collapsing protected/newNode)
        std::vector<DT::TopologyCandidate> badCands;
        for (int t = 0; t < static_cast<int>(trial.Elems.size()); ++t) {
            if (trial.isDelEle(t) || trial.isvirtualtet(t) || trial.ishulltet(t)) continue;
            if (DT::exceedsSkewnessLimit(trial.Elems[t].q))
                badCands.push_back(trial.topologyCandidate(t));
        }
        std::stable_sort(badCands.begin(), badCands.end(), [&](const DT::TopologyCandidate& a, const DT::TopologyCandidate& b) {
            return trial.Elems[a.tet].q < trial.Elems[b.tet].q;
        });
        for (const auto& c : badCands) {
            if (!trial.topologyCandidateCurrent(c)) continue;
            if (!DT::exceedsSkewnessLimit(trial.Elems[c.tet].q)) continue;
            collapseFn(trial, c.tet);
        }
        if (isLast) {
            runLocalFlips(trial, 0.85);
            runLocalSmooth(trial, newNode, false);
            runLocalFlips(trial, 0.88);
        }
        bestUpdated = false;
        const DT::SkewQuality q = recordBest();
        if (q.valid && q.nBad == 0 && DT::isBetterSkewQuality(initialRef, q)) break;
        // Stagnation: a full flip/smooth/collapse sweep that did not improve the best state
        // will not improve on the next identical sweep.
        if (!isLast && iter >= 1 && !bestUpdated) {
            runLocalFlips(trial, 0.85);
            runLocalSmooth(trial, newNode, false);
            runLocalFlips(trial, 0.88);
            recordBest();
            break;
        }
    }

    if (best.valid) best.restore(trial);
    trial.prepareQuality(0);
}

bool commitPrivateSkewPatch(DT& host, const SkewPatchData& patch, const DT& trial,
    size_t& outAddedNodes, DT::SkewQuality& outVerifiedAfter) {
    outAddedNodes = 0;
    const size_t origNodeCount = patch.toGlobal.size();
    if (trial.Nodes.size() < origNodeCount) return false;

    // 1. Verify fixed host vertices were not deleted or moved.
    for (size_t i = 0; i < origNodeCount; ++i) {
        if (!patch.localFixed[i]) continue;
        if (trial.Nodes[i].info < 0) return false;
        const int h = patch.toGlobal[i];
        for (int k = 0; k < 3; ++k) {
            if (trial.Nodes[i].pt[k] != host.Nodes[h].pt[k]) return false;
        }
    }

    // 2. Collect live physical tets and used local vertices.
    std::vector<int> liveTets;
    std::set<int> usedLocal;
    for (int t = 0; t < static_cast<int>(trial.Elems.size()); ++t) {
        if (trial.Elems[t].info < 0 || trial.Elems[t].geo == DT::virtualID) continue;
        if (trial.ghost != -1 && (trial.Elems[t].form[0] == trial.ghost ||
            trial.Elems[t].form[1] == trial.ghost || trial.Elems[t].form[2] == trial.ghost ||
            trial.Elems[t].form[3] == trial.ghost)) continue;
        liveTets.push_back(t);
        for (int v : trial.Elems[t].form) {
            if (v < 0 || v >= static_cast<int>(trial.Nodes.size()) || v == trial.ghost ||
                trial.Nodes[v].info < 0) return false;
            usedLocal.insert(v);
        }
    }
    if (liveTets.empty()) return false;

    // Every fixed vertex must remain used; identify added and deleted interior vertices.
    std::vector<int> newLocalNodes;
    std::vector<int> deletedHostNodes;
    std::map<int, int> localToKey; // >=0 for existing hostId, -(1+idx) for newLocalNodes[idx]
    for (size_t i = 0; i < origNodeCount; ++i) {
        if (patch.localFixed[i]) {
            if (!usedLocal.count(static_cast<int>(i))) return false;
            localToKey[static_cast<int>(i)] = patch.toGlobal[i];
        } else if (usedLocal.count(static_cast<int>(i))) {
            localToKey[static_cast<int>(i)] = patch.toGlobal[i];
        } else {
            deletedHostNodes.push_back(patch.toGlobal[i]);
        }
    }
    for (int v : usedLocal) {
        if (v >= static_cast<int>(origNodeCount)) {
            const int idx = static_cast<int>(newLocalNodes.size());
            newLocalNodes.push_back(v);
            localToKey[v] = -(idx + 1);
        }
    }

    auto keyCoord = [&](int key) -> const double* {
        if (key < 0) return trial.Nodes[newLocalNodes[-key - 1]].pt;
        const auto it = patch.localMap.find(key);
        if (it != patch.localMap.end() && !patch.localFixed[it->second])
            return trial.Nodes[it->second].pt;
        return host.Nodes[key].pt;
    };

    // 3. Validate geometry, orientation, volume conservation, manifoldness, and boundary match.
    long double oldVolume = 0, newVolume = 0;
    for (int t : patch.cells) oldVolume += host.calVolume(t);

    std::vector<Elem> replacement;
    replacement.reserve(liveTets.size());
    std::map<Face, PatchFace> faces;
    std::set<std::array<int, 4>> uniqueCells;
    DT::SkewQuality after;

    for (int lt : liveTets) {
        std::array<int, 4> kv;
        for (int i = 0; i < 4; ++i) kv[i] = localToKey.at(trial.Elems[lt].form[i]);
        auto sortedKey = kv;
        std::sort(sortedKey.begin(), sortedKey.end());
        if (std::adjacent_find(sortedKey.begin(), sortedKey.end()) != sortedKey.end() ||
            !uniqueCells.insert(sortedKey).second) return false;

        double* a = const_cast<double*>(keyCoord(kv[0]));
        double* b = const_cast<double*>(keyCoord(kv[1]));
        double* c = const_cast<double*>(keyCoord(kv[2]));
        double* d = const_cast<double*>(keyCoord(kv[3]));
        const double vol = GEOM_FUNC::orient3d(a, b, d, c);
        if (!std::isfinite(vol) || !(vol > std::max(0.0, host.minVolume_bw))) return false;
        newVolume += vol;

        const double q = DT::volumeSkewQuality(a, b, c, d);
        after.addQualityValue(q);
        if (!after.valid) return false;

        Elem e(kv[0], kv[1], kv[2], kv[3]);
        e.geo = patch.region;
        e.q = q;
        const int localIdx = static_cast<int>(replacement.size());
        for (int f = 0; f < 4; ++f) {
            const Face fk = faceKey(kv.data(), f);
            auto& entry = faces[fk];
            if (++entry.count > 2) return false;
            if (entry.count == 1) {
                entry.cell = localIdx;
                entry.face = f;
            } else {
                const auto& other = replacement[entry.cell];
                const double x = GEOM_FUNC::orient3d(
                    const_cast<double*>(keyCoord(fk[0])),
                    const_cast<double*>(keyCoord(fk[1])),
                    const_cast<double*>(keyCoord(fk[2])),
                    const_cast<double*>(keyCoord(kv[f])));
                const double y = GEOM_FUNC::orient3d(
                    const_cast<double*>(keyCoord(fk[0])),
                    const_cast<double*>(keyCoord(fk[1])),
                    const_cast<double*>(keyCoord(fk[2])),
                    const_cast<double*>(keyCoord(other.form[entry.face])));
                if (!((x < 0 && y > 0) || (x > 0 && y < 0))) return false;
                e.neig[f] = (static_cast<int32_t>(entry.cell) << 2) | entry.face;
                replacement[entry.cell].neig[entry.face] = (static_cast<int32_t>(localIdx) << 2) | f;
            }
        }
        replacement.push_back(e);
    }

    if (!after.valid || after.total == 0) return false;
    if (std::abs(newVolume - oldVolume) > 1e-10L * std::max(oldVolume, 1e-30L)) return false;
    if (!DT::isBetterSkewQuality(patch.before, after)) return false;

    size_t exterior = 0;
    for (const auto& item : faces) {
        if (item.second.count != 1) continue;
        ++exterior;
        if (item.first[0] < 0 || item.first[1] < 0 || item.first[2] < 0) return false;
        const auto it = patch.boundary.find(item.first);
        if (it == patch.boundary.end()) return false;
        const auto& b = it->second;
        if (b.outside < 0 || b.outside >= static_cast<int>(host.Elems.size()) ||
            host.isDelEle(b.outside) || host.getNeig(b.outside, b.outsideFace) != b.cell ||
            host.getNeigOrd(b.outside, b.outsideFace) != b.face) return false;
        const Face& tri = item.first;
        const double oldSide = GEOM_FUNC::orient3d(
            host.Nodes[tri[0]].pt, host.Nodes[tri[1]].pt, host.Nodes[tri[2]].pt,
            host.Nodes[host.Elems[b.cell].form[b.face]].pt);
        const int newOppKey = replacement[item.second.cell].form[item.second.face];
        const double newSide = GEOM_FUNC::orient3d(
            host.Nodes[tri[0]].pt, host.Nodes[tri[1]].pt, host.Nodes[tri[2]].pt,
            const_cast<double*>(keyCoord(newOppKey)));
        if (!((oldSide < 0 && newSide < 0) || (oldSide > 0 && newSide > 0))) return false;
    }
    if (exterior != patch.boundary.size()) return false;

    // Verify all host cells still live.
    for (int t : patch.cells) {
        if (t < 0 || t >= static_cast<int>(host.Elems.size()) || host.isDelEle(t)) return false;
    }

    // 4. Commit atomically to host mesh.
    const size_t count = replacement.size();
    const size_t originalElemSize = host.Elems.size();
    const size_t extraElems = count > patch.cells.size() ? count - patch.cells.size() : 0;
    std::vector<int> slots(count);
    for (size_t i = 0; i < count; ++i)
        slots[i] = i < patch.cells.size() ? patch.cells[i] : static_cast<int>(originalElemSize + i - patch.cells.size());
    auto freeCells = host.Evacancy;
    for (size_t i = count; i < patch.cells.size(); ++i) freeCells.push(patch.cells[i]);
    auto regionCount = host.GeoNum.find(patch.region);
    if (host.QuantityControl && regionCount == host.GeoNum.end()) return false;

    // Allocate new host nodes first.
    std::vector<int> allocatedHostNodes;
    allocatedHostNodes.reserve(newLocalNodes.size());
    try {
        for (int ln : newLocalNodes) {
            const Node& src = trial.Nodes[ln];
            allocatedHostNodes.push_back(host.addNode(src.pt[0], src.pt[1], src.pt[2], src.space));
        }
        host.Elems.reserve(originalElemSize + extraElems);
        for (size_t i = 0; i < extraElems; ++i) host.addElem(false);
    } catch (...) {
        for (int hn : allocatedHostNodes) host.DelNod(hn);
        throw;
    }

    // Update moved existing interior host nodes.
    for (size_t i = 0; i < origNodeCount; ++i) {
        if (patch.localFixed[i] || !usedLocal.count(static_cast<int>(i))) continue;
        const int h = patch.toGlobal[i];
        for (int k = 0; k < 3; ++k) host.Nodes[h].pt[k] = trial.Nodes[i].pt[k];
    }

    // Remap negative temporary keys to newly allocated host node IDs.
    for (auto& e : replacement) {
        for (int k = 0; k < 4; ++k) {
            if (e.form[k] < 0) e.form[k] = allocatedHostNodes[-e.form[k] - 1];
        }
        for (int f = 0; f < 4; ++f) {
            if (e.neig[f] >= 0)
                e.neig[f] = (static_cast<int32_t>(slots[e.neig[f] >> 2]) << 2) | (e.neig[f] & 3);
        }
    }
    for (const auto& item : faces) {
        if (item.second.count != 1) continue;
        const auto& b = patch.boundary.at(item.first);
        replacement[item.second.cell].neig[item.second.face] = (static_cast<int32_t>(b.outside) << 2) | b.outsideFace;
    }

    for (size_t i = 0; i < count; ++i) {
        host.Elems[slots[i]] = replacement[i];
        for (int n : replacement[i].form) host.Nodes[n].tet = slots[i];
    }
    for (const auto& item : faces) {
        if (item.second.count != 1) continue;
        const auto& b = patch.boundary.at(item.first);
        host.Elems[b.outside].neig[b.outsideFace] =
            (static_cast<int32_t>(slots[item.second.cell]) << 2) | item.second.face;
    }
    for (size_t i = count; i < patch.cells.size(); ++i) {
        auto& e = host.Elems[patch.cells[i]];
        std::fill(e.form, e.form + 4, -1);
        std::fill(e.neig, e.neig + 4, int32_t(-1));
        e.info = -1;
        e.geo = -1;
        e.q = -1;
    }
    host.Evacancy.swap(freeCells);

    for (int hn : deletedHostNodes) {
        host.skewProtectedNodes.erase(hn);
        host.DelNod(hn);
    }
    for (int hn : allocatedHostNodes) {
        host.skewProtectedNodes.insert(hn);
    }
    if (host.QuantityControl)
        regionCount->second += static_cast<int>(count) - static_cast<int>(patch.cells.size());

    if (host.susIdleStates.size() < host.Nodes.size())
        host.susIdleStates.resize(host.Nodes.size());
    for (int n : patch.toGlobal)
        if (n >= 0 && n < static_cast<int>(host.susIdleStates.size()))
            host.susIdleStates[n] = DT::SusIdleState{};

    outAddedNodes = newLocalNodes.size();
    outVerifiedAfter = after;
    return true;
}

struct InsertCandidatePoint {
    std::array<double, 3> pt{};
    double space = 0.0;
    std::array<int, 2> midpointEdge{{-1, -1}};
    int seedTet = -1;
    int locTet = -1;
};

struct PatchTetBox {
    int tet = -1;
    double minP[3]{};
    double maxP[3]{};
};

bool pointInPhysicalTet(DT& trial, int t, const double pt[3]) {
    if (t < 0 || t >= static_cast<int>(trial.Elems.size()) ||
        trial.isDelEle(t) || trial.isvirtualtet(t) || trial.ishulltet(t) ||
        trial.Elems[t].geo != 1) return false;
    const int* v = trial.Elems[t].form;
    for (int f = 0; f < 4; ++f) {
        int ia, ib, ic, id;
        DNC(f, ia, ib, ic, id);
        if (GEOM_FUNC::orient3d(
                const_cast<double*>(trial.Nodes[v[ib]].pt),
                const_cast<double*>(trial.Nodes[v[ic]].pt),
                const_cast<double*>(trial.Nodes[v[id]].pt),
                const_cast<double*>(pt)) < 0.0)
            return false;
    }
    return true;
}

int locatePatchTet(DT& trial, const std::vector<PatchTetBox>& boxes,
    const std::array<double, 3>& pt, int hintTet) {
    if (pointInPhysicalTet(trial, hintTet, pt.data())) return hintTet;
    for (const auto& b : boxes) {
        if (b.tet == hintTet) continue;
        if (pt[0] < b.minP[0] || pt[0] > b.maxP[0] ||
            pt[1] < b.minP[1] || pt[1] > b.maxP[1] ||
            pt[2] < b.minP[2] || pt[2] > b.maxP[2]) continue;
        if (pointInPhysicalTet(trial, b.tet, pt.data())) return b.tet;
    }
    return -1;
}

std::vector<InsertCandidatePoint> buildSkewInsertionCandidates(DT& trial, const std::vector<int>& badTets) {
    std::vector<InsertCandidatePoint> result;
    if (badTets.empty()) return result;

    // Precompute patch tet AABBs to discard out-of-domain candidates before planBW.
    std::vector<PatchTetBox> boxes;
    boxes.reserve(trial.Elems.size());
    for (int t = 0; t < static_cast<int>(trial.Elems.size()); ++t) {
        if (trial.isDelEle(t) || trial.isvirtualtet(t) || trial.ishulltet(t) ||
            trial.Elems[t].geo != 1) continue;
        const int* v = trial.Elems[t].form;
        PatchTetBox b;
        b.tet = t;
        for (int a = 0; a < 3; ++a) {
            double lo = trial.Nodes[v[0]].pt[a], hi = lo;
            for (int k = 1; k < 4; ++k) {
                const double c = trial.Nodes[v[k]].pt[a];
                if (c < lo) lo = c;
                if (c > hi) hi = c;
            }
            const double pad = std::max(1e-12, 1e-9 * (hi - lo));
            b.minP[a] = lo - pad;
            b.maxP[a] = hi + pad;
        }
        boxes.push_back(b);
    }

    // Estimate scale from the worst bad tet.
    const int primary = badTets[0];
    double maxLen2 = 0.0;
    for (int e = 0; e < 6; ++e) {
        const int a = trial.Elems[primary].form[Egid[e][0]];
        const int b = trial.Elems[primary].form[Egid[e][1]];
        maxLen2 = std::max(maxLen2, trial.distance2(trial.Nodes[a].pt, trial.Nodes[b].pt));
    }
    const double dedupTol2 = std::max(1e-18, 1e-6 * maxLen2);

    auto pushUnique = [&](const std::array<double, 3>& pt, double space,
        std::array<int, 2> edge, int seedTet) {
        for (double c : pt) if (!std::isfinite(c)) return;
        int loc = seedTet;
        if (edge[0] < 0) {
            loc = locatePatchTet(trial, boxes, pt, seedTet);
            if (loc < 0) return;
        }
        for (const auto& existing : result) {
            double d2 = 0.0;
            for (int k = 0; k < 3; ++k) {
                const double dk = pt[k] - existing.pt[k];
                d2 += dk * dk;
            }
            if (d2 < dedupTol2) return;
        }
        InsertCandidatePoint candidate;
        candidate.pt = pt;
        candidate.space = space;
        candidate.midpointEdge = edge;
        candidate.seedTet = seedTet;
        candidate.locTet = loc;
        result.push_back(candidate);
    };

    const size_t seedLimit = std::min<size_t>(badTets.size(), 2);
    for (size_t si = 0; si < seedLimit; ++si) {
        const int s = badTets[si];
        const auto& v = trial.Elems[s].form;
        // 1. Non-boundary edges sorted longest first.
        std::array<int, 6> order = {{0, 1, 2, 3, 4, 5}};
        std::array<double, 6> len2{};
        for (int e = 0; e < 6; ++e)
            len2[e] = trial.distance2(trial.Nodes[v[Egid[e][0]]].pt, trial.Nodes[v[Egid[e][1]]].pt);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return len2[a] == len2[b] ? a < b : len2[a] > len2[b];
        });
        int edgeAdded = 0;
        std::array<double, 3> longestMid{{0, 0, 0}};
        double longestMidSp = 0.0;
        bool hasLongestMid = false;
        for (int e : order) {
            const int a = v[Egid[e][0]], b = v[Egid[e][1]];
            if (trial.isBndEdg(a, b) || !(len2[e] > 0.0)) continue;
            std::array<double, 3> mid;
            for (int k = 0; k < 3; ++k) mid[k] = 0.5 * (trial.Nodes[a].pt[k] + trial.Nodes[b].pt[k]);
            const double sp = 0.5 * (trial.Nodes[a].space + trial.Nodes[b].space);
            if (si == 0 && !hasLongestMid) {
                longestMid = mid;
                longestMidSp = sp;
                hasLongestMid = true;
            }
            pushUnique(mid, sp, {{a, b}}, s);
            // Edge offsets on the longest 2 interior edges of the primary seed.
            if (si == 0 && edgeAdded < 2) {
                for (double frac : {0.33, 0.67}) {
                    std::array<double, 3> off;
                    for (int k = 0; k < 3; ++k)
                        off[k] = (1.0 - frac) * trial.Nodes[a].pt[k] + frac * trial.Nodes[b].pt[k];
                    const double osp = (1.0 - frac) * trial.Nodes[a].space + frac * trial.Nodes[b].space;
                    pushUnique(off, osp, {{a, b}}, s);
                }
            }
            ++edgeAdded;
            if (si > 0 && edgeAdded >= 2) break;
        }

        // 2. Tet centroid.
        std::array<double, 3> cen{{0, 0, 0}};
        double spCen = 0.0;
        for (int k = 0; k < 4; ++k) {
            for (int axis = 0; axis < 3; ++axis) cen[axis] += 0.25 * trial.Nodes[v[k]].pt[axis];
            spCen += 0.25 * trial.Nodes[v[k]].space;
        }
        pushUnique(cen, spCen, {{-1, -1}}, s);

        if (si == 0) {
            // 3. Cavity / 1-ring physical neighbor center and inward-shifted centroid.
            std::set<int> ringVerts(v, v + 4);
            std::vector<int> neighborOpps;
            for (int f = 0; f < 4; ++f) {
                const int nb = trial.getNeig(s, f);
                if (nb >= 0 && !trial.isDelEle(nb) && !trial.isvirtualtet(nb) && !trial.ishulltet(nb)) {
                    for (int nv : trial.Elems[nb].form) ringVerts.insert(nv);
                    const int opp = trial.Elems[nb].form[trial.getNeigOrd(s, f)];
                    if (opp != trial.ghost) neighborOpps.push_back(opp);
                }
            }
            if (!ringVerts.empty()) {
                std::array<double, 3> rcen{{0, 0, 0}};
                double rsp = 0.0;
                for (int rv : ringVerts) {
                    for (int axis = 0; axis < 3; ++axis) rcen[axis] += trial.Nodes[rv].pt[axis];
                    rsp += trial.Nodes[rv].space;
                }
                const double inv = 1.0 / static_cast<double>(ringVerts.size());
                for (int axis = 0; axis < 3; ++axis) rcen[axis] *= inv;
                rsp *= inv;
                pushUnique(rcen, rsp, {{-1, -1}}, s);
                std::array<double, 3> blend;
                for (int axis = 0; axis < 3; ++axis) blend[axis] = 0.5 * cen[axis] + 0.5 * rcen[axis];
                pushUnique(blend, 0.5 * (spCen + rsp), {{-1, -1}}, s);
                // Inward-nudged edge midpoints (essential for near-flat V=4 boundary slivers).
                if (hasLongestMid) {
                    for (double alpha : {0.10, 0.35}) {
                        std::array<double, 3> nudged;
                        for (int axis = 0; axis < 3; ++axis)
                            nudged[axis] = longestMid[axis] + alpha * (rcen[axis] - longestMid[axis]);
                        pushUnique(nudged, (1.0 - alpha) * longestMidSp + alpha * rsp, {{-1, -1}}, s);
                    }
                }
            }
            // Midpoint between tet centroid and physical face-neighbor opposite vertices.
            for (int opp : neighborOpps) {
                std::array<double, 3> p;
                for (int axis = 0; axis < 3; ++axis) p[axis] = 0.5 * (cen[axis] + trial.Nodes[opp].pt[axis]);
                pushUnique(p, 0.5 * (spCen + trial.Nodes[opp].space), {{-1, -1}}, s);
            }

            // 4. Inward optimal-altitude point above a boundary face of s (if any).
            for (int f = 0; f < 4; ++f) {
                int ia, ib, ic, id;
                DFC(f, ia, ib, ic, id);
                const int b = v[ib], c = v[ic], d = v[id], a = v[ia];
                if (!trial.isBndTri(b, c, d)) continue;
                const Eigen::Vector3d pb(trial.Nodes[b].pt), pc(trial.Nodes[c].pt),
                    pd(trial.Nodes[d].pt), pa(trial.Nodes[a].pt);
                const Eigen::Vector3d ab = pc - pb, ac = pd - pb;
                Eigen::Vector3d n = ab.cross(ac);
                const double nLen = n.norm();
                if (!(nLen > 1e-18)) continue;
                n /= nLen;
                if (n.dot(pa - pb) < 0) n = -n;
                const Eigen::Vector3d fcen = (pb + pc + pd) / 3.0;
                const double denom = 2.0 * nLen * nLen;
                Eigen::Vector3d fcc = pb + (ab.squaredNorm() * ac.cross(ab).cross(ac) +
                    ac.squaredNorm() * ab.cross(ac).cross(ab)) / std::max(denom, 1e-30);
                // Clamp circumcenter toward face centroid if far outside triangle.
                const double triR = (fcc - pb).norm();
                const double baseLen = std::sqrt(maxLen2);
                const Eigen::Vector3d base = 0.5 * fcen + 0.5 * fcc;
                for (double hScale : {0.40, 0.85}) {
                    const double hTarget = std::min(hScale * triR, 1.4 * baseLen);
                    const Eigen::Vector3d pOpt = base + hTarget * n;
                    pushUnique({{pOpt[0], pOpt[1], pOpt[2]}}, spCen, {{-1, -1}}, s);
                }
                const Eigen::Vector3d pMid = fcen + std::min(0.65 * triR, 0.9 * baseLen) * n;
                pushUnique({{pMid[0], pMid[1], pMid[2]}}, spCen, {{-1, -1}}, s);
            }

            // 5. Exact circumcenter of s.
            double cc[3] = {0, 0, 0};
            if (trial.calCircum(trial.Nodes[v[0]].pt, trial.Nodes[v[1]].pt,
                trial.Nodes[v[2]].pt, trial.Nodes[v[3]].pt, cc, nullptr)) {
                pushUnique({{cc[0], cc[1], cc[2]}}, spCen, {{-1, -1}}, s);
            }
        }
    }
    if (result.size() > 16) result.resize(16);
    return result;
}

} // namespace

int DT::optimizeSkewLocalCluster(const std::vector<int>& seedTets,
    bool allowInsertion, bool allowRemesh, int maxRings) {
    if (omp_in_parallel())
        throw std::logic_error("Skew local cluster optimization must run serially");
    if (!improve_step || !AniSol.empty() || improve_Metric != VOLUME_SKEWNESS_METRIC || seedTets.empty())
        return 0;

    // Filter live physical seeds sharing one region.
    int region = -1;
    std::vector<int> liveSeeds;
    std::set<int> seedSet;
    for (int t : seedTets) {
        if (t < 0 || t >= static_cast<int>(Elems.size()) || isDelEle(t) ||
            ishulltet(t) || isvirtualtet(t)) continue;
        if (region < 0) region = Elems[t].geo;
        if (Elems[t].geo != region) continue;
        if (seedSet.insert(t).second) liveSeeds.push_back(t);
    }
    if (liveSeeds.empty()) return 0;

    // A tet cannot be better than any of its fixed boundary faces (equal-volume skewness >=
    // equal-area skewness of every face), and a tet bounded by 4 fixed faces has zero DOF.
    // Drop geometrically locked tets from seeds instead of spending trials on them.
    auto geometricallyLocked = [&](int t) {
        int nBndFaces = 0;
        for (int f = 0; f < 4; ++f) {
            const Face face = faceKey(Elems[t].form, f);
            if (!isBndTri(face[0], face[1], face[2])) continue;
            ++nBndFaces;
            const double* p0 = Nodes[face[0]].pt;
            const double* p1 = Nodes[face[1]].pt;
            const double* p2 = Nodes[face[2]].pt;
            double e01[3], e02[3], e12[3], n[3];
            for (int k = 0; k < 3; ++k) {
                e01[k] = p1[k] - p0[k];
                e02[k] = p2[k] - p0[k];
                e12[k] = p2[k] - p1[k];
            }
            n[0] = e01[1] * e02[2] - e01[2] * e02[1];
            n[1] = e01[2] * e02[0] - e01[0] * e02[2];
            n[2] = e01[0] * e02[1] - e01[1] * e02[0];
            const double area = 0.5 * std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            const double a2 = e01[0] * e01[0] + e01[1] * e01[1] + e01[2] * e01[2];
            const double b2 = e02[0] * e02[0] + e02[1] * e02[1] + e02[2] * e02[2];
            const double c2 = e12[0] * e12[0] + e12[1] * e12[1] + e12[2] * e12[2];
            if (area <= 0) return true;
            // R = abc / (4A); equilateral area at radius R is 3*sqrt(3)/4 R^2.
            const double r2 = a2 * b2 * c2 / (16.0 * area * area);
            const double qFace = area / (0.75 * std::sqrt(3.0) * r2);
            if (exceedsSkewnessLimit(qFace + 1e-9) && qFace - Elems[t].q < 0.015) return true;
        }
        return nBndFaces >= 4;
    };
    {
        std::vector<int> kept;
        for (int t : liveSeeds) {
            if (exceedsSkewnessLimit(Elems[t].q) && geometricallyLocked(t)) continue;
            kept.push_back(t);
        }
        liveSeeds.swap(kept);
        seedSet = std::set<int>(liveSeeds.begin(), liveSeeds.end());
    }
    bool hasBadSeed = false;
    int worstSeed = liveSeeds[0];
    for (int t : liveSeeds) {
        if (Elems[t].q < Elems[worstSeed].q) worstSeed = t;
        if (exceedsSkewnessLimit(Elems[t].q)) hasBadSeed = true;
    }
    if (!hasBadSeed) return 0;

    constexpr size_t maxPatchCells = 220;
    constexpr size_t maxPatchNodes = 140;

    auto physical = [&](int t) {
        return t >= 0 && t < static_cast<int>(Elems.size()) && !isDelEle(t) &&
            !ishulltet(t) && !isvirtualtet(t) && Elems[t].geo == region;
    };
    auto canAdd = [&](int t, const std::set<int>& included) {
        if (!physical(t) || included.count(t)) return false;
        for (int f = 0; f < 4; ++f) {
            const Face face = faceKey(Elems[t].form, f);
            if (included.count(getNeig(t, f)) && isBndTri(face[0], face[1], face[2])) return false;
        }
        return true;
    };
    auto expandRing = [&](std::vector<int>& cells, std::set<int>& included, size_t limit) {
        const size_t orig = cells.size();
        for (size_t i = 0; i < orig; ++i) {
            const int t = cells[i];
            for (int f = 0; f < 4; ++f) {
                const Face face = faceKey(Elems[t].form, f);
                if (isBndTri(face[0], face[1], face[2])) continue;
                const int nb = getNeig(t, f);
                if (cells.size() >= limit || !canAdd(nb, included)) continue;
                included.insert(nb);
                cells.push_back(nb);
            }
        }
        return cells.size() > orig;
    };

    // Build candidate growing patches:
    // Include full host edge shells of interior edges of seeds (crucial for V=4
    // all-boundary tets so their interior edges are strictly inside the patch!)
    // as well as full stars of any interior vertices of seeds, then grow face rings.
    std::vector<SkewPatchData> patches;
    std::set<std::vector<int>> seenPatchSets;
    auto recordPatch = [&](const std::vector<int>& cells, const std::set<int>& included) {
        std::vector<int> sig = cells;
        std::sort(sig.begin(), sig.end());
        if (!seenPatchSets.insert(sig).second) return false;
        SkewPatchData p;
        if (finalizeSkewPatch(*this, region, cells, included, maxPatchNodes, p)) {
            patches.push_back(std::move(p));
            return true;
        }
        return false;
    };
    auto addAllowedConnected = [&](std::vector<int>& cells, std::set<int>& included,
                                   const std::set<int>& allowed, size_t limit) {
        bool grew = true;
        while (grew && cells.size() < limit) {
            grew = false;
            const size_t cur = cells.size();
            for (size_t i = 0; i < cur; ++i) {
                const int t = cells[i];
                for (int f = 0; f < 4; ++f) {
                    const Face face = faceKey(Elems[t].form, f);
                    if (isBndTri(face[0], face[1], face[2])) continue;
                    const int nb = getNeig(t, f);
                    if (cells.size() >= limit || !allowed.count(nb) || !canAdd(nb, included)) continue;
                    included.insert(nb);
                    cells.push_back(nb);
                    grew = true;
                }
            }
        }
    };

    // Candidate patch family 1: edge shell(s) of host-interior edges of the seeds
    // (plus shells of any boundary edge that lacks a boundary face in the seed).
    {
        std::vector<int> cells = liveSeeds;
        std::set<int> included(liveSeeds.begin(), liveSeeds.end());
        std::set<int> shellAllowed;
        std::vector<int> shell, shellPts;
        for (int t : liveSeeds) {
            for (int e = 0; e < 6; ++e) {
                const int ia = Egid[e][0], ib = Egid[e][1];
                const int a = Elems[t].form[ia], b = Elems[t].form[ib];
                if (a == ghost || b == ghost) continue;
                findShell(t, ia, ib, shell, shellPts);
                for (int st : shell) if (physical(st)) shellAllowed.insert(st);
            }
        }
        // First try just interior-edge shells (smallest closed cavity for V=4 edge split/flip).
        {
            std::set<int> intEdgeAllowed;
            for (int t : liveSeeds) {
                for (int e = 0; e < 6; ++e) {
                    const int ia = Egid[e][0], ib = Egid[e][1];
                    const int a = Elems[t].form[ia], b = Elems[t].form[ib];
                    if (a == ghost || b == ghost || isBndEdg(a, b)) continue;
                    findShell(t, ia, ib, shell, shellPts);
                    for (int st : shell) if (physical(st)) intEdgeAllowed.insert(st);
                }
            }
            if (!intEdgeAllowed.empty()) {
                addAllowedConnected(cells, included, intEdgeAllowed, maxPatchCells);
                recordPatch(cells, included);
            }
        }
        // Also add shells of all seed edges (covers boundary edges lacking a boundary face in seed).
        addAllowedConnected(cells, included, shellAllowed, maxPatchCells);
        recordPatch(cells, included);

        // Also include connected stars of interior vertices of the seeds.
        std::set<int> seedInteriorVerts;
        for (int t : liveSeeds) {
            for (int v : Elems[t].form) {
                if (!isbndpnt(v) && !lockV.count(v) && !periodic_P.count(v) && v != ghost)
                    seedInteriorVerts.insert(v);
            }
        }
        if (!seedInteriorVerts.empty()) {
            std::set<int> starAllowed;
            std::vector<int> star;
            for (int v : seedInteriorVerts) {
                findSphere(v, star);
                for (int st : star) if (physical(st)) starAllowed.insert(st);
            }
            addAllowedConnected(cells, included, starAllowed, maxPatchCells);
            recordPatch(cells, included);
        }

        // Expand face rings 1..maxRings.
        for (int ring = 1; ring <= maxRings; ++ring) {
            if (!expandRing(cells, included, maxPatchCells)) break;
            recordPatch(cells, included);
        }
    }

    // Pure face-ring expansion directly from liveSeeds (can stay manifold at
    // ring 2/3 even when an edge-shell union pinched while still small).
    if (patches.size() < 2 || patches.back().cells.size() < 24 || maxRings >= 3) {
        std::vector<int> cells = liveSeeds;
        std::set<int> included(liveSeeds.begin(), liveSeeds.end());
        for (int ring = 1; ring <= std::max(3, maxRings); ++ring) {
            if (!expandRing(cells, included, maxPatchCells)) break;
            recordPatch(cells, included);
        }
    }
    // Fall back to the worst single seed if a multi-tet block pinched.
    if (patches.empty() && liveSeeds.size() > 1) {
        std::vector<int> cells(1, worstSeed);
        std::set<int> included{worstSeed};
        for (int ring = 1; ring <= std::max(2, maxRings); ++ring) {
            if (!expandRing(cells, included, maxPatchCells)) break;
            recordPatch(cells, included);
        }
    }
    if (patches.empty()) {
        ++skewStats.localOptRejected;
        return 0;
    }

    // Sort patches from smaller to larger (Growing Cavity philosophy: solve locally first,
    // enlarge only if the smaller cavity cannot improve!).
    // Tier-1 (maxRings <= 2): test at most 2 sizes (smallest closed cavity + largest 2-ring).
    // Tier-2 (maxRings >= 3): Tier-1 already tested the small sizes, so keep only the largest 2.
    std::stable_sort(patches.begin(), patches.end(), [](const SkewPatchData& a, const SkewPatchData& b) {
        return a.cells.size() < b.cells.size();
    });
    const bool isTier2 = maxRings >= 3;
    if (liveSeeds.size() >= 6 && patches.size() > 1) {
        // Multi-tet bad blocks already carry their full neighborhood; test only the largest patch.
        SkewPatchData chosen = std::move(patches.back());
        patches.clear();
        patches.push_back(std::move(chosen));
    } else if (isTier2) {
        if (patches.size() > 2) {
            std::vector<SkewPatchData> selected;
            selected.reserve(2);
            selected.push_back(std::move(patches[patches.size() - 2]));
            selected.push_back(std::move(patches.back()));
            patches = std::move(selected);
        }
    } else if (patches.size() > 2) {
        std::vector<SkewPatchData> selected;
        selected.reserve(2);
        selected.push_back(std::move(patches.front()));
        selected.push_back(std::move(patches.back()));
        patches = std::move(selected);
    }

    auto tryCollapse = [](DT& m, int t) -> int { return m.collapsePoorTetShortEdge(t, 0); };

    // Try patches from smaller to larger (Growing Cavity philosophy: solve locally first,
    // enlarge only if the smaller cavity cannot improve!).
    int patchIdx = -1;
    for (auto& patch : patches) {
        ++patchIdx;
        int curTag = 0, bestTag = 0;
        std::unique_ptr<DT> bestTrial;
        DT::SkewQuality bestQuality;
        size_t bestAdded = std::numeric_limits<size_t>::max();
        bool foundImprovement = false;

        auto considerTrial = [&](std::unique_ptr<DT>& candTrial, size_t addedNodes) {
            const DT::SkewQuality q = evaluateTrialSkew(*candTrial);
            if (!DT::isBetterSkewQuality(patch.before, q)) return;
            // Do not spend a new interior node for a negligible improvement on a forced bad tet.
            if (addedNodes > 0 && q.nBad >= patch.before.nBad && q.nExtreme >= patch.before.nExtreme &&
                q.n95 >= patch.before.n95 && !(q.worst < patch.before.worst - 0.005)) return;
            bool take = !foundImprovement;
            if (!take) {
                if (q.nBad != bestQuality.nBad || q.nExtreme != bestQuality.nExtreme) {
                    take = DT::isPreferredSkewCandidate(bestQuality, q);
                } else if (addedNodes != bestAdded) {
                    // On equal bad/extreme count, prefer not adding vertices unless worst/energy gains significantly.
                    if (addedNodes < bestAdded) {
                        take = (q.worst <= bestQuality.worst + 0.005);
                    } else {
                        take = (q.worst < bestQuality.worst - 0.01 && q.n95 <= bestQuality.n95);
                    }
                } else {
                    take = DT::isPreferredSkewCandidate(bestQuality, q);
                }
            }
            if (take) {
                bestTrial = std::move(candTrial);
                bestQuality = q;
                bestAdded = addedNodes;
                bestTag = curTag;
                foundImprovement = true;
            }
        };

        // Build the local trial DT once per patch and reuse via snapshot across Strategy A & C.
        std::unique_ptr<DT> workTrial(new DT());
        const bool builtBase = buildTrialDT(*this, patch, *workTrial);
        SkewLocalSnapshot baseSnap;
        if (builtBase) baseSnap.capture(*workTrial, patch.before);

        // Strategy A: Existing-vertex local combined optimization (flips + multi-vertex smoothing + collapses).
        if (builtBase) {
            runLocalCombinedOpt(*workTrial, -1, 3, patch.before, tryCollapse);
            considerTrial(workTrial, 0);
            // If existing vertices already eliminated all bad cells in the patch, commit immediately!
            if (foundImprovement && bestQuality.nBad == 0) {
                size_t committedNodes = 0;
                DT::SkewQuality verified;
                if (commitPrivateSkewPatch(*this, patch, *bestTrial, committedNodes, verified)) {
                    ++skewStats.localOptAccepted;
                    return 1;
                }
                foundImprovement = false;
                bestTrial.reset();
            }
        }

        // Strategy C (Phase 2 & 3): Multi-candidate vertex insertion + immediate local combined opt.
        // Pre-screen all candidates read-only on baseTrial, group by exact cavity topology,
        // keep the best starting position per distinct cavity, and reuse a single trial DT snapshot.
        // Level 99 evaluates each patch independently of earlier point and cell growth.
        if (allowInsertion && builtBase) {
            if (!workTrial) {
                workTrial.reset(new DT());
                if (!buildTrialDT(*this, patch, *workTrial)) workTrial.reset();
            } else {
                baseSnap.restore(*workTrial);
            }
            if (workTrial) {
                DT* baseTrial = workTrial.get();
                std::vector<int> badTets;
                for (int t = 0; t < static_cast<int>(baseTrial->Elems.size()); ++t) {
                    if (baseTrial->isDelEle(t) || baseTrial->isvirtualtet(t) || baseTrial->ishulltet(t)) continue;
                    if (exceedsSkewnessLimit(baseTrial->Elems[t].q)) badTets.push_back(t);
                }
                std::stable_sort(badTets.begin(), badTets.end(), [&](int a, int b) {
                    return baseTrial->Elems[a].q < baseTrial->Elems[b].q;
                });
                const auto candidates = buildSkewInsertionCandidates(*baseTrial, badTets);
                std::set<int> badSet(badTets.begin(), badTets.end());

                auto planCoversBad = [&](const BWPlan& p) {
                    if (p.status != BWStatus::Ready) return false;
                    bool covers = false;
                    for (int ct : p.cavity) {
                        if (baseTrial->isvirtualtet(ct) || baseTrial->ishulltet(ct) ||
                            baseTrial->Elems[ct].geo != 1) return false;
                        if (badSet.count(ct)) covers = true;
                    }
                    for (const BWFace& f : p.faces) {
                        if (f.geo != 1) return false;
                    }
                    return covers;
                };
                auto cavityHash = [&](const BWPlan& p) -> uint64_t {
                    std::vector<int> c = p.cavity;
                    std::sort(c.begin(), c.end());
                    uint64_t h = 14695981039346656037ULL;
                    for (int ct : c) {
                        h ^= static_cast<uint64_t>(ct + 1);
                        h *= 1099511628211ULL;
                    }
                    return h;
                };
                auto scoreInitialFill = [&](const BWPlan& p) -> double {
                    double minQ = 1.0;
                    double pt[3] = {p.request.point[0], p.request.point[1], p.request.point[2]};
                    for (const BWFace& f : p.faces) {
                        const double q = DT::volumeSkewQuality(pt,
                            baseTrial->Nodes[f.vertices[0]].pt,
                            baseTrial->Nodes[f.vertices[1]].pt,
                            baseTrial->Nodes[f.vertices[2]].pt);
                        if (!(q > 0)) return 0.0;
                        minQ = std::min(minQ, q);
                    }
                    return minQ;
                };

                struct CavityCandidate {
                    int candIdx = -1;
                    double initMinQ = 0.0;
                    BWRequest req;
                    bool useMultiSeed = false;
                };
                std::unordered_map<uint64_t, CavityCandidate> bestByCavity;

                int candIdx = -1;
                for (const auto& cand : candidates) {
                    ++candIdx;
                    ++skewStats.insertAttempts;
                    BWRequest req;
                    req.info = 1;
                    req.trackAccess = false;
                    req.collectLockNodes = false;
                    req.acceptance = BWAcceptance::VolumeOnly;
                    req.seeds.push_back(cand.locTet >= 0 ? cand.locTet : cand.seedTet);
                    req.initShell = baseTrial->initBWshell;
                    req.point = cand.pt;
                    req.space = cand.space;
                    req.midpointEdge = cand.midpointEdge;

                    BWPlan& plan = baseTrial->serialBW.plan;
                    BWStatus status = planBW(*baseTrial, req, plan);
                    if (status != BWStatus::Ready && cand.midpointEdge[0] >= 0) {
                        status = planBWOnEdge(*baseTrial, req, plan);
                    }
                    bool usedMulti = false;
                    if (!planCoversBad(plan)) {
                        BWRequest mreq = req;
                        mreq.midpointEdge = {{-1, -1}};
                        mreq.fixedEdgePoint = true;
                        mreq.seeds.clear();
                        mreq.seeds.push_back(cand.seedTet);
                        if (cand.locTet >= 0 && cand.locTet != cand.seedTet)
                            mreq.seeds.push_back(cand.locTet);
                        for (int f = 0; f < 4; ++f) {
                            const int nb = baseTrial->getNeig(cand.seedTet, f);
                            if (nb >= 0 && nb != cand.locTet && !baseTrial->isDelEle(nb) &&
                                !baseTrial->isvirtualtet(nb) && !baseTrial->ishulltet(nb) &&
                                baseTrial->Elems[nb].geo == 1) {
                                mreq.seeds.push_back(nb);
                            }
                        }
                        if (mreq.seeds.size() > 1 && planBW(*baseTrial, mreq, plan) == BWStatus::Ready &&
                            planCoversBad(plan)) {
                            std::set<int> retained;
                            for (const BWFace& f : plan.faces)
                                retained.insert(f.vertices.begin(), f.vertices.end());
                            bool preservesAll = true;
                            for (int ct : plan.cavity)
                                for (int cv : baseTrial->Elems[ct].form)
                                    if (!retained.count(cv)) preservesAll = false;
                            if (!preservesAll) plan.status = BWStatus::Rejected;
                            else usedMulti = true;
                        }
                    }
                    if (!planCoversBad(plan)) continue;

                    const uint64_t ch = cavityHash(plan);
                    const double mq = scoreInitialFill(plan);
                    auto it = bestByCavity.find(ch);
                    if (it == bestByCavity.end() || mq > it->second.initMinQ) {
                        CavityCandidate& best = bestByCavity[ch];
                        best.candIdx = candIdx;
                        best.initMinQ = mq;
                        best.req = plan.request;
                        best.useMultiSeed = usedMulti;
                    }
                }

                std::vector<CavityCandidate> uniqueCands;
                uniqueCands.reserve(bestByCavity.size());
                for (auto& kv : bestByCavity) uniqueCands.push_back(std::move(kv.second));
                std::sort(uniqueCands.begin(), uniqueCands.end(), [](const CavityCandidate& a, const CavityCandidate& b) {
                    return a.initMinQ == b.initMinQ ? a.candIdx < b.candIdx : a.initMinQ > b.initMinQ;
                });
                const bool densePatch = patch.before.nBad >= 10;
                const size_t maxUniqueCavities = densePatch ? 2 : 3;
                if (uniqueCands.size() > maxUniqueCavities) uniqueCands.resize(maxUniqueCavities);

                if (!uniqueCands.empty()) {
                    const int optIters = densePatch ? 2 : 3;
                    bool dirty = false;

                    for (const auto& uc : uniqueCands) {
                        if (!workTrial) {
                            workTrial.reset(new DT());
                            if (!buildTrialDT(*this, patch, *workTrial)) { workTrial.reset(); continue; }
                            dirty = false;
                        } else if (dirty) {
                            baseSnap.restore(*workTrial);
                            dirty = false;
                        }
                        BWPlan& plan = workTrial->serialBW.plan;
                        if (planBW(*workTrial, uc.req, plan) != BWStatus::Ready) continue;
                        const int newNode = workTrial->commitInteriorInsertion();
                        if (newNode < 0) continue;
                        dirty = true;

                        runLocalCombinedOpt(*workTrial, newNode, optIters, patch.before, tryCollapse);
                        curTag = 10 + uc.candIdx;
                        considerTrial(workTrial, 1);

                        // Early exit if we achieved zero bad cells in the patch with good worst skewness.
                        if (foundImprovement && bestQuality.nBad == 0 && bestQuality.worst < 0.89) break;
                        if (densePatch && foundImprovement && bestQuality.nBad + 1 < patch.before.nBad) break;
                    }
                }
            }
        }

        // Strategy B (fallback only): run Delaunay/SPR reconnection on compact patches when
        // neither existing-vertex combined opt (A) nor cavity insertion (C) improved this patch.
        if (!foundImprovement && allowRemesh && topologyRemeshTrialBudget > 0 &&
            patch.before.nBad < 10 && patch.cells.size() <= 100) {
            --topologyRemeshTrialBudget;
            auto runDelaunayReconnection = [&](bool stripMovableInterior) {
                try {
                    Mesh remesh;
                    std::vector<int> subToPatch;
                    std::map<int, int> patchToSub;
                    if (!stripMovableInterior) {
                        remesh.V = patch.mesh.V;
                        remesh.F = patch.mesh.F;
                        subToPatch.resize(patch.toGlobal.size());
                        for (size_t i = 0; i < patch.toGlobal.size(); ++i) subToPatch[i] = static_cast<int>(i);
                    } else {
                        size_t movableCount = 0;
                        for (size_t i = 0; i < patch.toGlobal.size(); ++i)
                            if (!patch.localFixed[i]) ++movableCount;
                        if (movableCount == 0) return;
                        for (size_t i = 0; i < patch.toGlobal.size(); ++i) {
                            if (!patch.localFixed[i]) continue;
                            patchToSub[static_cast<int>(i)] = static_cast<int>(subToPatch.size());
                            subToPatch.push_back(static_cast<int>(i));
                            remesh.V.push_back(patch.mesh.V[i]);
                        }
                        for (const auto& f : patch.mesh.F) {
                            remesh.F.push_back({{patchToSub.at(f[0]), patchToSub.at(f[1]),
                                patchToSub.at(f[2]), f[3]}});
                        }
                    }

                    std::unique_ptr<DT> tRem(new DT());
                    tRem->meshLogger = std::make_shared<spdlog::logger>("skew_remesh_trial",
                        std::make_shared<spdlog::sinks::null_sink_mt>());
                    Args rargs;
                    rargs.infolevel = 0; rargs.refine = 0; rargs.optlevel = 0;
                    rargs.nthread = 1; rargs.constrain = 1; rargs.outlogfile = 0;
                    if (tRem->tetrahedralize(remesh, rargs) == 0 || remesh.T.empty()) return;
                    if (remesh.V.size() != subToPatch.size()) return;

                    std::map<std::array<double, 3>, int> coordToPatch;
                    for (int pi : subToPatch) {
                        if (!coordToPatch.emplace(patch.mesh.V[pi], pi).second) return;
                    }
                    std::vector<int> perm(remesh.V.size(), -1);
                    for (size_t i = 0; i < remesh.V.size(); ++i) {
                        auto it = coordToPatch.find(remesh.V[i]);
                        if (it == coordToPatch.end()) return;
                        perm[i] = it->second;
                    }
                    SkewPatchData remPatch = patch;
                    remPatch.mesh.T.clear();
                    for (const auto& cell : remesh.T) {
                        remPatch.mesh.T.push_back({{perm[cell[0]], perm[cell[1]],
                            perm[cell[2]], perm[cell[3]], 1}});
                    }
                    std::unique_ptr<DT> tPost(new DT());
                    if (buildTrialDT(*this, remPatch, *tPost)) {
                        runLocalCombinedOpt(*tPost, -1, 3, patch.before, tryCollapse);
                        curTag = stripMovableInterior ? 2 : 1;
                        considerTrial(tPost, 0);
                    }
                } catch (const std::bad_alloc&) { throw; }
                catch (...) {}
            };

            runDelaunayReconnection(false);
            if (!foundImprovement) {
                runDelaunayReconnection(true);
            }
        }

        if (foundImprovement && bestTrial) {
            size_t committedNodes = 0;
            DT::SkewQuality verified;
            if (commitPrivateSkewPatch(*this, patch, *bestTrial, committedNodes, verified)) {
                if (committedNodes > 0) skewStats.insertSuccess += committedNodes;
                ++skewStats.localOptAccepted;
                if (infolevel > 1) {
                    meshLogger->debug(
                        "Skew local opt accepted: cells={} bad={}->{} worst={:.6f}->{:.6f} addedNodes={} patch={}/{} tag={}",
                        patch.cells.size(), patch.before.nBad, verified.nBad,
                        patch.before.worst, verified.worst, committedNodes, patchIdx, patches.size(), bestTag);
                }
                return 1;
            }
        }
    }

    ++skewStats.localOptRejected;
    return 0;
}

}
