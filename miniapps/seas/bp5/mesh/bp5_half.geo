// SCEC BP5 mesh, y >= 0 half, for a mesh that is mirror-symmetric about the fault plane
// (Chunhui Zhao, 2026-12-06).  scripts/mirror_mesh.py reflects this half across Y = 0:
//
//   gmsh -3 bp5/mesh/bp5_half.geo -setnumber res_f 2.5 -format msh22 -o half.msh
//   python3 scripts/mirror_mesh.py half.msh bp5/mesh/bp5_mirror_2500m.msh \
//       --plane-attr 0 --keep-plane-attr 7:5
//
// Geometry, sizes and units (km) are Tandem's examples/tandem/3d/bp5.geo (sha256 31ef57a3...,
// the file behind bp5/mesh/reference/bp5_tandem_*.msh), restricted to the Y >= 0 box:
// fault 100 km x 40 km on Y = 0, box X in [-200, 200], Y in [0, 100], Z in [-100, 0],
// mesh size res at every volume point and res_f at every fault point, the three nucleation
// rectangles embedded in the fault (geometry only, as in Tandem).
//
// Why: Tandem's BP5 meshes are not mirror-symmetric about Y = 0 (about half the nodes have a
// mirror partner), so the discrete fault normal stress changes with slip although the exact
// change is zero.  On a mirror mesh the discrete solution of a symmetric BP5 run is exactly
// antisymmetric, the same as a half-domain model (plan bp5-half-domain-plan-rev1, Result 3).
//
// Physical groups: surface 1 = top Z = 0 and bottom Z = -100 (natural), 3 = fault, 5 = far
// walls (Dirichlet), 7 = the rest of the Y = 0 plane (in the full mesh this is the interior
// creeping plane with the imposed jump, attribute 5 as in Tandem's mesh: mirror_mesh.py
// --keep-plane-attr 7:5 keeps those triangles once and renames them 5); volume 1.
// Needs gmsh with OpenCASCADE (cloud / Mac gmsh 4.15; Vista's gmsh/4.15.0 module has none),
// so the mirrored mesh is committed.

DefineConstant[ res =   {40, Min 0, Max 1000, Name "Resolution" } ];
DefineConstant[ res_f = {1, Min 0, Max 1000, Name "Fault resolution" } ];

h_s = 2;
h_t = 2;
H = 12;
l = 60;
W_f = 40;
l_f = 100;
w = 12;

X0 = -200;
X1 = -X0;
Y1 = 100;
Z0 = -100;

eps = 1e-3;

SetFactory("OpenCASCADE");
Box(2) = {X0, 0, Z0, X1-X0, Y1, -Z0};

fault = news;
Rectangle(fault) = {-l_f/2, 0, 0, l_f, W_f};
Rotate{ {1, 0, 0}, {0, 0, 0}, -Pi/2} { Surface{fault}; }

nuc1 = news;
Rectangle(nuc1) = {-l/2-h_t, 0, -h_s, l+2*h_t, 2*h_t + H};
Rotate{ {1, 0, 0}, {0, 0, -h_s}, -Pi/2} { Surface{nuc1}; }

nuc2 = news;
Rectangle(nuc2) = {-l/2, 0, -h_s-h_t, l, H};
Rotate{ {1, 0, 0}, {0, 0, -h_s-h_t}, -Pi/2} { Surface{nuc2}; }

nuc3 = news;
Rectangle(nuc3) = {-l/2, 0, -h_s-h_t, w, H};
Rotate{ {1, 0, 0}, {0, 0, -h_s-h_t}, -Pi/2} { Surface{nuc3}; }

v() = BooleanFragments{ Volume{2}; Delete; }{ Surface{fault,nuc1,nuc2,nuc3}; Delete; };

fault() = Surface In BoundingBox{-l_f/2-eps, -eps, -W_f-eps, l_f/2+eps, eps, W_f+eps};
plane() = Surface In BoundingBox{X0-eps, -eps, Z0-eps, X1+eps, eps, eps};
plane() -= fault();
top() = Surface In BoundingBox{X0-eps, -eps, -eps, X1+eps, Y1+eps, eps};
bottom() = Surface In BoundingBox{X0-eps, -eps, Z0-eps, X1+eps, Y1+eps, Z0+eps};
diri() = Surface{:};
diri() -= top();
diri() -= bottom();
diri() -= fault();
diri() -= plane();

MeshSize{ PointsOf{Volume{:};} } = res;
MeshSize{ PointsOf{Surface{fault()};} } = res_f;

Physical Surface(1) = {bottom(),top()};
Physical Surface(3) = {fault()};
Physical Surface(5) = {diri()};
Physical Surface(7) = {plane()};
Physical Volume(1) = {v()};

Mesh.MshFileVersion = 2.2;
