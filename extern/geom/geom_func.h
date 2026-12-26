/* ----------------------------------------------------------------------------
 * ----------------------------------------------------------------------------
 *
 * 面向网格生成的几何函数库 (版本号：0.1)
 * Geometry Function Library for Mesh Generation (Version 0.1)
 *
 * 陈建军 中国 浙江大学工程与科学计算研究中心
 * 版权所有	  2012年11月28日
 * Chen Jianjun  Center for Engineering & Scientific Computation,
 * Zhejiang University, P. R. China
 * Copyright reserved, 28/11/2012
 *
 * 联系方式
 *   电话：+86-571-87951883
 *   传真：+86-571-87953167
 *   邮箱：chenjj@zju.edu.cn
 * For further information, please conctact
 *  Tel: +86-571-87951883
 *  Fax: +86-571-87953167
 * Mail: chenjj@zju.edu.cn
 *
 * ------------------------------------------------------------------------------
 * ------------------------------------------------------------------------------*/
#ifndef __dt_geom_func_h__
#define __dt_geom_func_h__

#include <stdio.h>
namespace dt {
	namespace GEOM_FUNC
	{
		// extern double orient2d(double *pa, double *pb, double *pc);
		// extern double orient3d(double *pa, double *pb, double *pc, double *pd);
		// extern void exactinit();

		int cmpTwoTriDir(double*, double*, double*, double*, double*, double*);
		/* 线面相交判断 */
		int lnFacInt(double ln1[], double ln2[],
			double fac1[], double fac2[], double fac3[],
			double pnt[], int* val,
			int edgFac1 = -1, int edgFac2 = -1, int edgFac3 = -1,
			double* pt1 = NULL, double* pt2 = NULL, double* pt3 = NULL);

		//double exactinit_threadSafe();

					/* extern the predicates */
		extern double macheps;
		extern double exactinit();
        // Only enable while every query point remains in this coordinate box.
        // State is local to the calling thread and restored on every exit.
        class PredicateFilterScope {
        public:
            PredicateFilterScope(const double lower[3], const double upper[3]);
            ~PredicateFilterScope();
            PredicateFilterScope(const PredicateFilterScope&) = delete;
            PredicateFilterScope& operator=(const PredicateFilterScope&) = delete;
        private:
            double previousOrient, previousSphere;
        };
		extern thread_local double orientStaticBound;
		extern thread_local double sphereStaticBound;
		double fixedSplitPoint(double s1, double s2, double pnt1, double pnt2);
		double orient2d(double* pa, double* pb, double* pc);
		double orient3d_slow(double* pa, double* pb, double* pc, double* pd);
		inline double orient3d(double* pa, double* pb, double* pc, double* pd)
		{
			const double adx = pa[0] - pd[0], bdx = pb[0] - pd[0], cdx = pc[0] - pd[0];
			const double ady = pa[1] - pd[1], bdy = pb[1] - pd[1], cdy = pc[1] - pd[1];
			const double adz = pa[2] - pd[2], bdz = pb[2] - pd[2], cdz = pc[2] - pd[2];
			const double det = adz * (bdx * cdy - cdx * bdy)
				+ bdz * (cdx * ady - adx * cdy)
				+ cdz * (adx * bdy - bdx * ady);
			if (det > orientStaticBound || -det > orientStaticBound) return det;
			return orient3d_slow(pa, pb, pc, pd);
		}
		//double orient2dIn3dAbsFast(double* pa, double* pb, double* pc);
		double orient3dexact(double* pa, double* pb, double* pc, double* pd);
		double incircle(double*, double*, double*, double*);
		double insphere_slow(double* pa, double* pb, double* pc, double* pd, double* pe);
		inline double insphere(double* pa, double* pb, double* pc, double* pd, double* pe)
		{
			const double aex = pa[0] - pe[0], bex = pb[0] - pe[0], cex = pc[0] - pe[0], dex = pd[0] - pe[0];
			const double aey = pa[1] - pe[1], bey = pb[1] - pe[1], cey = pc[1] - pe[1], dey = pd[1] - pe[1];
			const double aez = pa[2] - pe[2], bez = pb[2] - pe[2], cez = pc[2] - pe[2], dez = pd[2] - pe[2];
			const double ab = aex * bey - bex * aey;
			const double bc = bex * cey - cex * bey;
			const double cd = cex * dey - dex * cey;
			const double da = dex * aey - aex * dey;
			const double ac = aex * cey - cex * aey;
			const double bd = bex * dey - dex * bey;
			const double abc = aez * bc - bez * ac + cez * ab;
			const double bcd = bez * cd - cez * bd + dez * bc;
			const double cda = cez * da + dez * ac + aez * cd;
			const double dab = dez * ab + aez * bd + bez * da;
			const double alift = aex * aex + aey * aey + aez * aez;
			const double blift = bex * bex + bey * bey + bez * bez;
			const double clift = cex * cex + cey * cey + cez * cez;
			const double dlift = dex * dex + dey * dey + dez * dez;
			const double det = (dlift * abc - clift * dab) + (blift * cda - alift * bcd);
			if (det > sphereStaticBound || -det > sphereStaticBound) return det;
			return insphere_slow(pa, pb, pc, pd, pe);
		}
		double insphereexact(double* pa, double* pb, double* pc, double* pd, double* pe);
		int proj_coplanr_points(double p1[3], double p2[3], double p3[3], double p4[][3], double proj1[2], double proj2[2], double proj3[2], double proj4[][2], int nOth);
		double vec_val(double* vec);
#if defined(__cplusplus) || defined(c_plusplus)
		extern "C" {
#endif
			void norm_3p(double* p1, double* p2, double* p3, double* normal);
			int tri_tri_overlap_test_3d(double p1[3], double q1[3], double r1[3], double p2[3], double q2[3], double r2[3]);
			//extern int one_node_same_tri_tri_overlap_3d(double p1[3], double q1[3], double r1[3],
			//	double p2[3], double q2[3], double r2[3]);  //zhaodawei add 2010-07-16

#if defined(__cplusplus) || defined(c_plusplus)
		}
#endif

		/* -----------------------------------------------------------------------------------
		 * 这是一个判定1条线段和三角形是否相交的代码，并返回交点位置
		 * -----------------------------------------------------------------------------------*/
		enum LIN_TRI_INT_TYPE
		{
			LTI_INTERSECT_NUL = 0,
			LTI_INTERSECT_NOD,
			LTI_INTERSECT_EDG,
			LTI_INTERSECT_FAC,
			LTI_INTERSECT_INS,			/* 直线完全在平面里 */
			LTI_INTERSECT_DEG_FACE		/* 这是临时设置的枚举变量，今后可能会被替换。
										   表示输入的面片为退化面片，目前暂不判定一个
										   退化的面片是否和线相交（没有这个需求）*/
		};

		/* -----------------------------------------------------------------------------------
		 * 辅助函数，假设p1/p2/p3/p4共面，将p1/p2/p3/p4向使得p1p2p3投影面积最大的坐标平面投影
		 * 如果p1p2p3是退化面片，返回0，否则，返回1
		 * -----------------------------------------------------------------------------------*/
		int proj_four_coplanr_points(double p1[3], double p2[3], double p3[3], double p4[3],
			double proj1[2], double proj2[2], double proj3[2], double proj4[2]);

		/* -----------------------------------------------------------------------------------
		 * 这是一个判定1条线段和三角形是否相交的代码(2D)，并返回交点位置
		 * 相交类型：
		 * PNT 相交于1个点（intCod返回点的编号0~2，i代表面的第i个顶点）：
		 * EDG 相交于1条边（intCod返回边的编号0~2，i代表(i,(i+1)%3形成的边)
		 * FAC 相交于1个面
		 * intPnt返回交点的值
		 * 注意：在共面情形下，一条线可能会和一个面的两条边都相交，此时，
		 * 根据调用该算法的边界恢复过程需求，我们只返回离得最近的那个交点
		 * 当将这个代码用于表面可能相交的情形时，我们需要根据具体情况进行更新
		 * -----------------------------------------------------------------------------------*/
		int lin_tri_intersect2d(double linep[2][2], double facep[3][2], int* intTyp, int* intCod, double intPnt[2]);

		/* -----------------------------------------------------------------------------------
		 * 这是一个判定1个位于面上的3维点和面的关系
		 * 相交类型：
		 * PNT 相交于1个点（intCod返回点的编号0~2，i代表面的第i个顶点）：
		 * EDG 相交于1条边（intCod返回边的编号0~2，i代表(i,(i+1)%3形成的边)
		 * FAC 相交于1个面
		 * intPnt返回交点的值
		 * -----------------------------------------------------------------------------------*/
		extern int pnt_tri_intersect3d(double poinp[3], double facep[3][3], int* intTyp, int* intCod, double intPnt[3]);

		extern int lin_tri_intersect3d(double linep[2][3], double facep[3][3], int* intTyp, int* intCod, double intPnt[3], bool bEpsilon = true);

		extern int lin_tri_intersect3d_idx(int iline[2], int iface[3], double linep[2][3], double facep[3][3], int* intTyp, int* intCod, double intPnt[3], bool bEpsilon = true);

		extern int lin_lin_intersect3d_idx_noOverlapPnt(int iline[2][2], double linep[2][2][3], int intTyp[2], int intIdx[2]);

		// 0: 不相交
		// 1: 相交于唯一点，intPnt 有效
		// 2: 共线重叠，交集不是唯一点，intPnt 不建议使用
		extern int lin_lin_intersect3d_exact(double linep[2][2][3],int intTyp[2],int intIdx[2],double intPnt[3]);

		extern int isintersect_oneSharePoint(int iface[], int iline[], double facep[][3], double linep[][3], int* intTyp, int* intCod, double intPnt[3]);

		/* ------------------------------------------------------------------------------------
		 * 线面相交判断
		 * 这是一个过渡函数，我们尝试用lin_tri_intersect3d去实现它，并逐步替代它
		 * ---------------------------------------------------------------------------------- */
		int lnFacInt2(double ln1[], double ln2[],
			double fac1[], double fac2[], double fac3[],
			double pnt[], int* val,
			int edgFac1 = -1, int edgFac2 = -1, int edgFac3 = -1,
			double* pt1 = NULL, double* pt2 = NULL, double* pt3 = NULL, bool bEpsilon = true);

		/* -----------------------------------------------------------------------------------
		 * 这是一个判定2个三角面片是否相交的代码，它将在small polyhedron reconnection算法中调用
		 * -----------------------------------------------------------------------------------*/
		int tri_tri_intersect3d(int facei1[3], int facei2[3], double facep1[3][3], double facep2[3][3]);
		int tri_tri_intersect3d_fast(int facei1[3], int facei2[3], double* facep1[3], double* facep2[3]);

		//#zyj 下面的函数进行了修改，以便能返回所有的交点
		int lin_tri_intersect3d_V2(double linep[2][3], double facep[3][3], int* intCnt, int intTyp[2], int intCod[2], double intPnt[2][3], double tolerance);
		int lin_tri_intersect2d_V2(double linep[2][2], double facep[3][2], int* intCnt, int intTyp[2], int intCod[2], double intPnt[2][2], double tolerance);
		int pnt_tri_intersect3d_V2(double poinp[3], double facep[3][3], int* intTyp, int* intCod, double intPnt[3], double tolerance);

		extern int lin_tri_intersect3d_check(double linep[2][3], double facep[3][3]);

		/* 计算一个四面体单元的形状质量值 */
		extern double tetrahedron_gamma(double p1[3], double p2[3], double p3[3], double p4[3]);
	}
}

#endif