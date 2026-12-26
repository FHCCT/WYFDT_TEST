#ifndef dt_define_h
#define dt_define_h

#include <cstdint>
#include <type_traits>
#include <vector>

namespace dt {
#define PI 3.1415926535897932
#define ANGLE2RADIO(x) (x*PI)/180
#define RADIO2ANGLE(x) (x*180.0)/PI
#define EXCEPTIONSTRING(x) std::logic_error((x).c_str())

	struct Node
	{
		double pt[3];			/* coords. */
		float space;			/* target size */
		int32_t tet;			/* point to tet */
		int32_t info;			/* <0 deleted, or remap/temp counter */
		uint8_t type;			/* 0: interior, 1: facet, 2/4+: corner, 3: segment */

		Node() : pt{0.0, 0.0, 0.0}, space(0.0f), tet(0), info(0), type(0) {}
		Node(double x, double y, double z) : pt{x, y, z}, space(0.0f), tet(0), info(0), type(0) {}
		Node(double x, double y, double z, double s)
			: pt{x, y, z}, space(static_cast<float>(s)), tet(0), info(0), type(0) {}
		Node(const Node&) = default;
		Node& operator=(const Node&) = default;
	};
	static_assert(sizeof(Node) == 40, "Node must stay compact at 40 bytes");
	static_assert(std::is_trivially_copyable<Node>::value, "Node must be trivially copyable");

	struct Elem
	{
		int32_t form[4];
		int32_t neig[4];		/* (neig << 2) | order, or -1 (up to 536M tets) */
		int32_t info;			/* <0 deleted; bits 0..30 flags/temp index */
		int32_t geo;			/* 0 is virtual */
		double q;				/* quality cache */

		Elem() : form{-1, -1, -1, -1}, neig{-1, -1, -1, -1}, info(0), geo(-1), q(-1.0) {}
		Elem(int a, int b, int c, int d) : form{a, b, c, d}, neig{-1, -1, -1, -1}, info(0), geo(-1), q(-1.0) {}
		Elem(const Elem&) = default;
		Elem& operator=(const Elem&) = default;
	};
	static_assert(sizeof(Elem) == 48, "Elem must stay compact at 48 bytes");
	static_assert(std::is_trivially_copyable<Elem>::value, "Elem must be trivially copyable");

	struct SurTri
	{
		int form[3];			  /* forming points */
		//int edgs[3];			  /* surface edges */
		int parent;				  /*parent */
		int info;				  /* 0=init;
								   * 1=recovered;
								   * < 0 flip deepth;(between boundary recover)
								   * -100 ,destroyed surEdg
								   * else:subTri */
	};

	struct SurEdg
	{
		int iStart, iEnd;		/* start & end point */
		std::vector<int> face;
		//int parent;
		int constrain;			//1,2(given)
		int geo;
		int info;				/* 0=init;
								 * 1=recovered;
								 * < 0 flip deepth;(between boundary recover)
								 * -100 ,destroyed surEdg
								 * else:subEdg */

		SurEdg() : iStart(0), iEnd(0), face(), constrain(0), geo(0),info(0) {}
	};

	/*coding& decoding of elemental entities(nodes / edges / faces)*/
	/*
	* DNC : Decoding Node Codes
	* Known : nc, code of node A
	* Unknown : ib, ic, id, codes of three other nodes
	*/
#define DNC(nc, ia, ib, ic, id)			   \
	ia = (nc);							   \
	switch ((nc))					       \
	{									   \
	case 0:	ib = 1; ic = 2; id = 3;	break; \
	case 1: ib = 3; ic = 2; id = 0; break; \
	case 2:	ib = 0; ic = 1; id = 3;	break; \
	case 3:	ib = 2; ic = 1; id = 0;	break; \
	}
	/*
	* DDNC : Decoding Node Codes
	* Known : ic,id
	* Unknown : ia, ib
	*/
#define DDNC(ia, ib, ic, id)				\
	switch ((ic)){							\
	case 0:									\
		switch((id)){						\
		case 1:ia = 2; ib = 3;	break;		\
		case 2:ia = 3; ib = 1;	break;		\
		case 3:ia = 1; ib = 2;	break;		\
		}break;								\
	case 1:									\
		switch((id)){						\
		case 0:ia = 3; ib = 2;	break;		\
		case 2:ia = 0; ib = 3;	break;		\
		case 3:ia = 2; ib = 0;	break;		\
		}break;								\
	case 2:									\
		switch((id)){						\
		case 0:ia = 1; ib = 3;	break;		\
		case 1:ia = 3; ib = 0;	break;		\
		case 3:ia = 0; ib = 1;	break;		\
		}break;								\
	case 3:									\
		switch((id)){						\
		case 0:ia = 2; ib = 1;	break;		\
		case 1:ia = 0; ib = 2;	break;		\
		case 2:	ia = 1; ib = 0;	break;		\
		}break;								\
	}

	/*
	* DFC: Decoding Face Codes
	* Known : fa, code of face BCD
	* Unknown : ia, ib, ic, id, codes of 4 nodes
	*/
#define DFC(fa, ia, ib, ic, id)				\
	ia = (fa);								\
	switch ((fa))							\
	{										\
	case 0: ib = 1; ic = 3; id = 2; break;	\
	case 1:	ib = 2; ic = 3; id = 0; break;	\
	case 2:	ib = 0; ic = 3; id = 1; break;	\
	case 3:	ib = 0; ic = 1; id = 2; break;	\
	}

	//Edge point ID
	const int Egid[6][2] = { {0,1},{0,2},{0,3},{1,2},{1,3},{2,3} };
	// multiscale_sort Table
	const int  Trans[8][3][8] = {
		{{0,2,6,4,5,7,3,1 },{0,4,5,1,3,7,6,2 },{0,1,3,2,6,7,5,4 }},
		{{1,3,7,5,4,6,2,0 },{1,5,4,0,2,6,7,3 },{1,0,2,3,7,6,4,5 }},
		{{2,0,4,6,7,5,1,3 },{2,6,7,3,1,5,4,0 },{2,3,1,0,4,5,7,6 }},
		{{3,1,5,7,6,4,0,2 },{3,7,6,2,0,4,5,1 },{3,2,0,1,5,4,6,7 }},
		{{4,6,2,0,1,3,7,5 },{4,0,1,5,7,3,2,6 },{4,5,7,6,2,3,1,0 }},
		{{5,7,3,1,0,2,6,4 },{5,1,0,4,6,2,3,7 },{5,4,6,7,3,2,0,1 }},
		{{6,4,0,2,3,1,5,7 },{6,2,3,7,5,1,0,4 },{6,7,5,4,0,1,3,2 }},
		{{7,5,1,3,2,0,4,6 },{7,3,2,6,4,0,1,5 },{7,6,4,5,1,0,2,3 }}
	};
	const int HbTab[8] = { 0,1,0,2,0,1,0,0 };
}
#endif