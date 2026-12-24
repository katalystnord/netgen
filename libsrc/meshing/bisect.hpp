#ifndef NETGEN_BISECT_HPP
#define NETGEN_BISECT_HPP

#include <mydefs.hpp>
#include "basegeom.hpp"
#include "meshclass.hpp"

namespace netgen
{

class BisectionOptions
{
public:
  const char * outfilename;
  const char * mlfilename;
  const char * refinementfilename;
  const char * femcode;
  int maxlevel;
  int usemarkedelements;
  bool refine_hp = false;
  bool refine_p = false;
  bool onlyonce = false;
  DLL_HEADER BisectionOptions ();
};

class ZRefinementOptions
{
public:
  int minref;
  DLL_HEADER ZRefinementOptions();
};



DLL_HEADER extern void BisectTetsCopyMesh (Mesh &, const NetgenGeometry *,
                                BisectionOptions & opt);

DLL_HEADER extern void ZRefinement (Mesh &, const class NetgenGeometry *,
                         ZRefinementOptions & opt);





/// What RepairSecondOrder found and did.
struct SecondOrderRepair
{
  int folded = 0;              ///< TET10s folded by their middle nodes
  int mended = 0;              ///< of them, sound after the repair
  int together = 0;            ///< of the mended, only with elements around them
  int straightenedInside = 0;  ///< middle nodes inside the domain put straight
  int drawnIn = 0;             ///< middle nodes on the surface drawn towards straight
  double maxOffset = 0;        ///< the farthest a drawn-in node moved from the geometry
  int left = 0;                ///< still folded (even with straight edges)
};

class DLL_HEADER Refinement
{
 const NetgenGeometry& geo;

public:
 Refinement (const NetgenGeometry& ageo) : geo(ageo) {}
 virtual ~Refinement () {}
  
  void Refine (Mesh & mesh) const;
  void Refine (Mesh & mesh);
  void Bisect (Mesh & mesh, class BisectionOptions & opt, Array<double, ElementIndex> * quality_loss = NULL) const;

  void MakeSecondOrder (Mesh & mesh) const;
  void MakeSecondOrder (Mesh & mesh);

  void ValidateSecondOrder (Mesh & mesh);
  /// Mends TET10s folded by their middle nodes, each on its own: its
  /// middle nodes inside the domain are put straight (costing the
  /// geometry nothing); if it is still folded, its middle nodes on the
  /// surface are drawn towards straight, 3/4, 1/2, 1/4 or all of their
  /// bow, the least that leaves it and every element sharing them sound.
  /// Where nothing does, it is put straight altogether, and so is each
  /// element that this folds, on outwards. (2026-12-24)
  /// Folded: the Jacobian, with the corners' orientation, not positive at
  /// a corner, a middle node or the centre. (GridForge, 2026-12-09)
  static SecondOrderRepair RepairSecondOrder (Mesh & mesh);
  void ValidateRefinedMesh (Mesh & mesh, 
                            Array<PointIndices<2>, PointIndex> & parents);
  
  virtual void LocalizeEdgePoints(Mesh & /* mesh */) const {;}
};

} // namespace netgen

#endif // NETGEN_BISECT_HPP
