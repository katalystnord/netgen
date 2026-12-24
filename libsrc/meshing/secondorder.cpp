 #include <mystdlib.h>
#include "meshing.hpp"


namespace netgen
{

  void Refinement :: MakeSecondOrder (Mesh & mesh) const
  {
    const_cast<Refinement&> (*this).MakeSecondOrder(mesh);
  }

  
  void Refinement :: MakeSecondOrder (Mesh & mesh)
  {
    /*
      Berlin, 2014: if we have curved surface elements, keep them !
    */

    mesh.ComputeNVertices();
    // mesh.SetNP(mesh.GetNV());
    mesh.SetNP(mesh.GetNP());  // setup multilevel-table

    ClosedHashTable<SortedPointIndices<2>, PointIndex> between(2*mesh.GetNP() + 8);

    for (auto & seg : mesh.LineSegments())
      {
        if (seg.GetType() == SEGMENT3)
          between.Set(SortedPointIndices<2>(seg[0],seg[1]), seg[2]);
      }
    
    
    for (const Element2dRef & el : mesh.SurfaceElements())
      {

        static int betw_trig[3][3] =
          { { 1, 2, 3 }, { 0, 2, 4 }, { 0, 1, 5 } };
        static int betw_quad6[2][3] =
          { { 0, 1, 4 }, { 3, 2, 5 } };
        static int betw_quad8[4][3] =
          { { 0, 1, 4 }, { 3, 2, 5 },
            { 0, 3, 6 }, { 1, 2, 7 } };
      
        int onp = 0;
        int (*betw)[3] = NULL;
        switch (el.GetType())
          {
          case TRIG6:
            {
              betw = betw_trig;
              onp = 3;
              break;
            }
          case QUAD6: 
            {
              betw = betw_quad6;
              onp = 4;
              break;
            }
          case QUAD8: 
            {
              betw = betw_quad8;
              onp = 4;
              break;
            }
          default:
            ;
          }
        
        if (betw)
          for (int j = 0; j < el.GetNP()-onp; j++)
            {
              SortedPointIndices<2> i2 (el[betw[j][0]], el[betw[j][1]]);
              between.Set (i2, el[onp+j]);
            }
      }
      

    bool thinlayers = 0;
    for (ElementIndex ei : mesh.VolumeElements().Range())
      if (mesh[ei].GetType() == PRISM ||
          mesh[ei].GetType() == PRISM12)
        thinlayers = 1;
    

    for (SegmentIndex si : mesh.LineSegments().Range())
      {
        Segment & el = mesh.LineSegment(si);

        SortedPointIndices<2> i2 (el[0], el[1]);

        if (between.Used(i2))
          el[2] = between.Get(i2);
        else
          {
            Point<3> pb;
            EdgePointGeomInfo ngi;
            geo.PointBetweenEdge(mesh.Point (el[0]),
                                 mesh.Point (el[1]), 0.5,
                                 mesh.GetEdgeDescriptor(el.GetIndex()).SurfNr(0), mesh.GetEdgeDescriptor(el.GetIndex()).SurfNr(1),
                                 el.EPGeomInfo(0), el.EPGeomInfo(1),
                                 pb, ngi, mesh.GetEdgeDescriptor(el.GetIndex()).EdgeNr());
          
            el[2] = mesh.AddPoint (pb, mesh.Point(el[0]).GetLayer(), 
                                   EDGEPOINT);
            between.Set (i2, el[2]);
          }
      }

    // refine surface elements
    for (auto sei : mesh.SurfaceElements().Range())
      {
        const Element2dRef & el = mesh[sei];

        int onp = 0;
      
        Element2d newel(TRIG);
        newel.SetIndex (el.GetIndex());

        static int betw_trig[3][3] =
          { { 1, 2, 3 },
            { 0, 2, 4 },
            { 0, 1, 5 } };
        static int betw_quad6[2][3] =
          { { 0, 1, 4 },
            { 3, 2, 5 } };
        static int betw_quad8[4][3] =
          { { 0, 1, 4 },
            { 3, 2, 5 },
            { 0, 3, 6 },
            { 1, 2, 7 } };
        int (*betw)[3] = NULL;
      
        switch (el.GetType())
          {
          case TRIG:
          case TRIG6:
            {
              betw = betw_trig;
              newel.SetType (TRIG6);
              onp = 3;
              break;
            }
          case QUAD:
          case QUAD6: 
          case QUAD8:
            {
              if (thinlayers)
                {
                  betw = betw_quad6;
                  newel.SetType (QUAD6);
                }
              else
                {
                  betw = betw_quad8;
                  newel.SetType (QUAD8);
                }
              onp = 4;
              break;
            }
          default:
            PrintSysError ("Unhandled element in secondorder:", int(el.GetType()));
          }

        for (int j = 0; j < onp; j++)
          {
            newel[j] = el[j];
            newel.GeomInfoPi(j+1) = el.GeomInfoPi(j+1);
          }
      
        int nnp = newel.GetNP();
        for (int j = 0; j < nnp-onp; j++)
          {
            PointIndex pi1 = newel[betw[j][0]];
            PointIndex pi2 = newel[betw[j][1]];
          
            SortedPointIndices<2> i2 (pi1, pi2);
          
            if (between.Used(i2))
              {
                newel[onp+j] = between.Get(i2);
                // interpolate GeomInfo for the midpoint
                PointGeomInfo gi;
                gi.trignum = el.GeomInfoPi(betw[j][0]+1).trignum;
                gi.u = 0.5 * (el.GeomInfoPi(betw[j][0]+1).u + el.GeomInfoPi(betw[j][1]+1).u);
                gi.v = 0.5 * (el.GeomInfoPi(betw[j][0]+1).v + el.GeomInfoPi(betw[j][1]+1).v);
                // the point may be set by a segment, on the edge curve
                if (auto surfnr = mesh.GetFaceDescriptor(el.GetIndex()).SurfNr();
                    surfnr > 0 && surfnr <= geo.GetNFaces())
                  geo.GetFace(surfnr-1).UpdateGeomInfo (mesh.Point(newel[onp+j]), gi);
                newel.GeomInfoPi(onp+j+1) = gi;
              }
            else
              {
                Point<3> pb;
                PointGeomInfo newgi;
                geo.PointBetween(mesh.Point (pi1),
                                 mesh.Point (pi2), 0.5, 
                                 mesh.GetFaceDescriptor(el.GetIndex ()).SurfNr(),
                                 el.GeomInfoPi (betw[j][0]+1),
                                 el.GeomInfoPi (betw[j][1]+1),
                                 pb, newgi);

                newel[onp+j] = mesh.AddPoint (pb, mesh.Point(pi1).GetLayer(), 
                                              SURFACEPOINT);
                newel.GeomInfoPi(onp+j+1) = newgi;
                between.Set (i2, newel[onp+j]);
              }
          }
      
        mesh.SetSurfaceElement (sei, newel);
      }

 
    //    int i, j;



    // refine volume elements
    // for (int i = 1; i <= mesh.GetNE(); i++)
    for (ElementIndex ei : mesh.VolumeElements().Range())
      {
        auto el = mesh.VolumeElement(ei);
        int onp = 0;

        Element newel(TET);
        newel.SetIndex (el.GetIndex());

        static int betw_tet[6][3] =
          { { 0, 1, 4 },
            { 0, 2, 5 },
            { 0, 3, 6 },
            { 1, 2, 7 },
            { 1, 3, 8 },
            { 2, 3, 9 } };
        static int betw_prism[6][3] =
          {
            { 0, 2, 6 },
            { 0, 1, 7 },
            { 1, 2, 8 },
            { 3, 5, 9 },
            { 3, 4, 10 },
            { 4, 5, 11 },
          };
        static int betw_prism15[9][3] =
          {
           { 0, 1, 6 },
           { 0, 2, 7 },
           { 1, 2, 8 },
           { 0, 3, 9 },
           { 1, 4, 10 },
           { 2, 5, 11 },
           { 3, 4, 12 },
           { 3, 5, 13 },
           { 4, 5, 14 }
          };
        static int betw_pyramid[8][3] =
          {
           { 0, 1, 5 },
           { 3, 2, 6 },
           { 3, 0, 7 },
           { 1, 2, 8 },
           { 0, 4, 9 },
           { 1, 4, 10 },
           { 2, 4, 11 },
           { 3, 4, 12 }
          };
        static int betw_hex[12][3] =
          {
            { 0, 1, 8 },
            { 2, 3, 9 },
            { 3, 0, 10 },
            { 1, 2, 11 },
            { 4, 5, 12 },
            { 6, 7, 13 },
            { 7, 4, 14 },
            { 5, 6, 15 },
            { 0, 4, 16 },
            { 1, 5, 17 },
            { 2, 6, 18 },
            { 3, 7, 19 },
          };
        
        int (*betw)[3] = NULL;

        switch (el.GetType())
          {
          case TET:
          case TET10:
            {
              betw = betw_tet;
              newel.SetType (TET10);
              onp = 4;
              break;
            }
          case PRISM:
          case PRISM12:
            {
              betw = betw_prism;
              newel.SetType (PRISM12);
              onp = 6;
              break;
            }
          case PRISM15:
            {
              betw = betw_prism15;
              newel.SetType(PRISM15);
              onp = 6;
              break;
            }
          case PYRAMID:
          case PYRAMID13:
            {
              betw = betw_pyramid;
              newel.SetType(PYRAMID13);
              onp = 5;
              break;
            }
          case HEX:
          case HEX20:
            {
              betw = betw_hex;
              newel.SetType (HEX20);
              onp = 8;
              break;
            }
          default:
            PrintSysError ("MakeSecondOrder, illegal vol type ", int(el.GetType()));
          }


        for (int j = 0; j < onp; j++)
          newel[j] = el[j];
        int nnp = newel.GetNP();

        for (int j = 0; j < nnp-onp; j++)
          {
            SortedPointIndices<2> i2 (newel[betw[j][0]], newel[betw[j][1]]);
            auto [pi1, pi2] = i2;
          
            if (between.Used(i2))
              newel.PNum(onp+1+j) = between.Get(i2);
            else
              {
                newel.PNum(onp+1+j) = mesh.AddPoint
                  (Center (mesh[pi1], mesh[pi2]),
                   mesh[pi1].GetLayer(), 
                   INNERPOINT);

                between.Set (i2, newel.PNum(onp+1+j));
              }
          }

        mesh.SetVolumeElement (ei, newel);
      }


    // makes problems after linear mesh refinement, since
    // 2nd order identifications are not removed
    // update identification tables
    for (int i = 1; i <= mesh.GetIdentifications().GetMaxNr(); i++)
      {
        idmap_type identmap;
        mesh.GetIdentifications().GetMap (i, identmap);

        for (auto [i2, newpi] : between)
          {
              if (!identmap[i2[0]].IsValid() || !identmap[i2[1]].IsValid()) continue;
              PointIndices<2> oi2(identmap[i2[0]], 
                                  identmap[i2[1]]);
              oi2.Sort();
              if (between.Used (oi2))
                {
                  PointIndex onewpi = between.Get(oi2);
                  mesh.GetIdentifications().Add (newpi, onewpi, i);
                }
          }

        /*
        for (int j = 1; j <= between.GetNBags(); j++)
          for (int k = 1; k <= between.GetBagSize(j); k++)
            {
              IVec<2> i2;
              int newpi;
              between.GetData (j, k, i2, newpi);
              IVec<2> oi2(identmap.Get(i2[0]),
                          identmap.Get(i2[1]));
              oi2.Sort();
              if (between.Used (oi2))
                {
                  int onewpi = between.Get(oi2);
                  mesh.GetIdentifications().Add (newpi, onewpi, i);
                }
            }
        */
      }


    //  mesh.mglevels++;
    size_t oldsize = mesh.mlbetweennodes.Size();
    mesh.mlbetweennodes.SetSize(mesh.GetNP());
    for (PointIndex pi : mesh.mlbetweennodes.Range().Modify(oldsize, 0))
      mesh.mlbetweennodes[pi] = { PointIndex::INVALID, PointIndex::INVALID };

    /*
    for (i = 1; i <= between.GetNBags(); i++)
      for (j = 1; j <= between.GetBagSize(i); j++)
        {
          IVec<2> oldp;
          int newp;
          between.GetData (i, j, oldp, newp);
          mesh.mlbetweennodes.Elem(newp) = oldp;
        }
    */

    for (auto [i2, newpi] : between)
      mesh.mlbetweennodes[newpi] = i2;

    mesh.ComputeNVertices();
    mesh.RebuildSurfaceElementLists();
    //  ValidateSecondOrder (mesh);
  }


  namespace
  {
    // TET10's middle node 4+k lies between corners tet10Edges[k].
    const int tet10Edges[6][2] = { {0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3} };

    double Det3 (const double a[3], const double b[3], const double c[3])
    {
      return a[0] * (b[1]*c[2] - b[2]*c[1]) - a[1] * (b[0]*c[2] - b[2]*c[0])
        + a[2] * (b[0]*c[1] - b[1]*c[0]);
    }

    template <typename EL>
    bool FoldedTet10 (const EL & el, const Mesh & mesh)
    {
      double x[10][3];
      for (int i = 0; i < 10; i++)
        for (int d = 0; d < 3; d++)
          x[i][d] = mesh[el[i]](d);
      double e[3][3];
      for (int k = 0; k < 3; k++)
        for (int d = 0; d < 3; d++)
          e[k][d] = x[k+1][d] - x[0][d];
      const double sign = Det3 (e[0], e[1], e[2]);
      if (sign == 0) return true;
      // The corners, the middle nodes and the centre, in barycentric
      // coordinates.
      double at[11][4] = {};
      for (int i = 0; i < 4; i++) at[i][i] = 1;
      for (int k = 0; k < 6; k++)
        at[4+k][tet10Edges[k][0]] = at[4+k][tet10Edges[k][1]] = 0.5;
      for (int i = 0; i < 4; i++) at[10][i] = 0.25;
      // d lambda_i / d xi, xi = (lambda_1, lambda_2, lambda_3).
      const double dl[4][3] = { {-1,-1,-1}, {1,0,0}, {0,1,0}, {0,0,1} };
      for (auto & l : at)
        {
          double J[3][3] = {};   // J[d][k] = d x_d / d xi_k
          auto add = [&] (int node, const double dn[3])
          {
            for (int d = 0; d < 3; d++)
              for (int k = 0; k < 3; k++)
                J[d][k] += x[node][d] * dn[k];
          };
          for (int i = 0; i < 4; i++)
            {
              double dn[3];
              for (int k = 0; k < 3; k++) dn[k] = (4 * l[i] - 1) * dl[i][k];
              add (i, dn);
            }
          for (int m = 0; m < 6; m++)
            {
              const int i = tet10Edges[m][0], j = tet10Edges[m][1];
              double dn[3];
              for (int k = 0; k < 3; k++) dn[k] = 4 * (l[j] * dl[i][k] + l[i] * dl[j][k]);
              add (4+m, dn);
            }
          const double c0[3] = { J[0][0], J[1][0], J[2][0] };
          const double c1[3] = { J[0][1], J[1][1], J[2][1] };
          const double c2[3] = { J[0][2], J[1][2], J[2][2] };
          if (Det3 (c0, c1, c2) * sign <= 0) return true;
        }
      return false;
    }
  }

  SecondOrderRepair Refinement :: RepairSecondOrder (Mesh & mesh)
  {
    SecondOrderRepair r;
    auto bad = [&] (ElementIndex ei)
    {
      auto el = mesh[ei];
      return el.GetType() == TET10 && FoldedTet10 (el, mesh);
    };

    TBitArray<ElementIndex> pending(mesh.GetNE());
    pending.Clear();
    Array<ElementIndex> folded;
    for (ElementIndex ei : mesh.VolumeElements().Range())
      if (bad (ei))
        {
          folded.Append (ei);
          pending.SetBit (ei);
        }
    r.folded = folded.Size();
    if (!r.folded) return r;

    TBitArray<PointIndex> onSurface(mesh.GetNP());
    onSurface.Clear();
    for (auto sel : mesh.SurfaceElements())
      for (int j = 0; j < sel.GetNP(); j++)
        onSurface.SetBit (sel[j]);
    const auto elementsOf = mesh.CreatePoint2ElementTable();

    // Sound: the element, and every element sharing a moved node that is
    // not itself waiting its turn.
    auto sound = [&] (ElementIndex ei, FlatArray<PointIndex> moved)
    {
      if (bad (ei)) return false;
      for (PointIndex p : moved)
        for (ElementIndex other : elementsOf[p])
          if (!pending.Test (other) && bad (other))
            return false;
      return true;
    };

    Array<ElementIndex> alone;  // not to be mended on their own
    for (ElementIndex ei : folded)
      {
        pending.Clear (ei);
        if (!bad (ei)) { r.mended++; continue; }  // mended by a neighbour's turn
        PointIndex el[10];
        for (int i = 0; i < 10; i++) el[i] = mesh[ei][i];
        ArrayMem<PointIndex, 6> inside, surface;
        ArrayMem<Point<3>, 6> insideWas, surfaceWas, surfaceStraight;
        for (int k = 0; k < 6; k++)
          {
            const PointIndex m = el[4+k];
            const Point<3> straight = Center (mesh[el[tet10Edges[k][0]]], mesh[el[tet10Edges[k][1]]]);
            if (onSurface.Test (m))
              {
                surface.Append (m);
                surfaceWas.Append (mesh[m]);
                surfaceStraight.Append (straight);
              }
            else
              {
                inside.Append (m);
                insideWas.Append (mesh[m]);
                mesh[m] = straight;
              }
          }
        if (inside.Size() && !sound (ei, inside) && !surface.Size())
          {
            // Nothing else to move, and straight inside did not do it.
            for (int k = 0; k < inside.Size(); k++) mesh[inside[k]] = insideWas[k];
            alone.Append (ei);
            continue;
          }
        if (!bad (ei) && sound (ei, inside))
          {
            r.straightenedInside += inside.Size();
            r.mended++;
            continue;
          }
        bool done = false;
        for (double t : { 0.75, 0.5, 0.25, 0.0 })
          {
            for (int k = 0; k < surface.Size(); k++)
              mesh[surface[k]] = surfaceStraight[k] + t * (surfaceWas[k] - surfaceStraight[k]);
            ArrayMem<PointIndex, 6> moved;
            for (PointIndex p : inside) moved.Append (p);
            for (PointIndex p : surface) moved.Append (p);
            if (sound (ei, moved))
              {
                done = true;
                r.straightenedInside += inside.Size();
                r.drawnIn += surface.Size();
                for (int k = 0; k < surface.Size(); k++)
                  r.maxOffset = max2 (r.maxOffset, (1 - t) * Dist (surfaceWas[k], surfaceStraight[k]));
                break;
              }
          }
        if (done)
          r.mended++;
        else
          {
            for (int k = 0; k < inside.Size(); k++) mesh[inside[k]] = insideWas[k];
            for (int k = 0; k < surface.Size(); k++) mesh[surface[k]] = surfaceWas[k];
            alone.Append (ei);
          }
      }

    // Those that could not be mended on their own: all their middle nodes
    // put straight, and so on out to each element that folds, until none
    // does. With every side straight an element is sound if its corners are.
    for (ElementIndex ei : alone)
      {
        if (!bad (ei)) { r.mended++; continue; }  // by another's turn
        Array<ElementIndex> todo;
        Array<PointIndex> moved;
        Array<Point<3>> was;
        TBitArray<ElementIndex> seen(mesh.GetNE());
        seen.Clear();
        todo.Append (ei);
        seen.SetBit (ei);
        bool sound = true;
        for (size_t at = 0; at < todo.Size() && sound; at++)
          {
            PointIndex el[10];
            for (int i = 0; i < 10; i++) el[i] = mesh[todo[at]][i];
            const size_t from = moved.Size();
            for (int k = 0; k < 6; k++)
              {
                const Point<3> straight = Center (mesh[el[tet10Edges[k][0]]], mesh[el[tet10Edges[k][1]]]);
                if (Dist (mesh[el[4+k]], straight) == 0) continue;
                moved.Append (el[4+k]);
                was.Append (mesh[el[4+k]]);
                mesh[el[4+k]] = straight;
              }
            sound = !bad (todo[at]);
            for (size_t k = from; k < moved.Size() && sound; k++)
              for (ElementIndex other : elementsOf[moved[k]])
                if (!seen.Test (other) && !pending.Test (other) && bad (other))
                  {
                    todo.Append (other);
                    seen.SetBit (other);
                  }
          }
        if (!sound)
          {
            for (size_t k = moved.Size(); k-- > 0; ) mesh[moved[k]] = was[k];
            r.left++;
            continue;
          }
        r.mended++;
        r.together++;
        for (size_t k = 0; k < moved.Size(); k++)
          if (onSurface.Test (moved[k]))
            {
              r.drawnIn++;
              r.maxOffset = max2 (r.maxOffset, Dist (was[k], mesh[moved[k]]));
            }
          else
            r.straightenedInside++;
      }
    return r;
  }

  void Refinement :: ValidateSecondOrder (Mesh & mesh)
  {
    PrintMessage (3, "Validate mesh");
    int np = mesh.GetNP();
    // int i, j;
    Array<PointIndices<2>, PointIndex> parents(np);
    for (auto & p : parents)
      { p[0].Invalidate(); p[1].Invalidate(); }

    // for (int i = 1; i <= ne; i++)
    for (auto el : mesh.VolumeElements())
      {
        if (el.GetType() == TET10)
          {
            static int betweentab[6][3] =
              { { 1, 2, 5 },
                { 1, 3, 6 },
                { 1, 4, 7 },
                { 2, 3, 8 },
                { 2, 4, 9 },
                { 3, 4, 10 } };
            for (int j = 0; j < 6; j++)
              {
                PointIndex f1 = el.PNum (betweentab[j][0]);
                PointIndex f2 = el.PNum (betweentab[j][1]);
                PointIndex son = el.PNum (betweentab[j][2]);
                parents[son] = PointIndices<2>(f1, f2);
              }
          }
      }

    ValidateRefinedMesh (mesh, parents);
  }


  void Refinement ::
  ValidateRefinedMesh (Mesh & mesh, 
                       Array<PointIndices<2>, PointIndex> & parents)
  {
    // int i, j, k;
  
    // homotopy method

    int ne = mesh.GetNE();

    int cnttrials = 100;
    int wrongels = 0;
    // for (int i = 1; i <= ne; i++)
    for (ElementIndex ei : mesh.VolumeElements().Range())
      if (mesh.VolumeElement(ei).CalcJacobianBadness (mesh.Points()) > 1e10)
        {
          wrongels++;
          mesh.VolumeElement(ei).Flags().badel = 1;
        }
      else
        mesh.VolumeElement(ei).Flags().badel = 0;

    double facok = 0;
    double factry;

    BitArray illegalels(ne+1);
    illegalels.Clear();

      
    if (wrongels)
      {
        cout << "WARNING: " << wrongels << " illegal element(s) found" << endl;

        int np = mesh.GetNP();
        Array<Point<3>, PointIndex> should(np);
        Array<Point<3>, PointIndex> can(np);

        for (PointIndex pi : mesh.Points().Range())
          should[pi] = can[pi] = mesh[pi];

        for (PointIndex pi : parents.Range())
          if (parents[pi][0].IsValid())
            can[pi] = Center (can[parents[pi][0]], can[parents[pi][1]]);

        TBitArray<PointIndex> boundp(np);
        boundp.Clear();
        /*
        for (int i = 1; i <= mesh.GetNSE(); i++)
          {
            const Element2dRef & sel = mesh.SurfaceElement(i);
        */
        for (auto sel : mesh.SurfaceElements())
          for (int j = 0; j < sel.GetNP(); j++)
            boundp.SetBit(sel[j]);
        // }


        (*testout) << "bpoints:" << endl;
        for (PointIndex pi : mesh.Points().Range())
          if (boundp.Test(pi))
            (*testout) << pi << endl;

        double lam = 0.5;

        while (facok < 1-1e-8 && cnttrials > 0)
          {
            lam *= 4;
            if (lam > 2) lam = 2;

            do
              {
                //            cout << "trials: " << cnttrials << endl;
                lam *= 0.5;
                cnttrials--;

                cout << "lam = " << lam << endl;

                factry = lam + (1-lam) * facok;
                cout << "trying: " << factry << endl;

                for (PointIndex pi : mesh.Points().Range())
                  if (boundp.Test(pi))
                    {
                      for (int j = 0; j < 3; j++)
                        mesh[pi](j) = 
                          lam * should[pi](j) +
                          (1-lam) * can[pi](j);
                    }
                  else
                    mesh[pi] = Point<3> (can[pi]);
              
                //            (*testout) << "bad els: " << endl;
                wrongels = 0;
                for (ElementIndex i : T_Range<ElementIndex>(ne))
                  
                  {
                    if (!illegalels.Test(i.Nr1()) && 
                        mesh[i].
                        CalcJacobianBadness(mesh.Points()) > 1e10)
                      {
                        wrongels++;
                        auto el = mesh[i];
                        el.Flags().badel = 1;
                     
                      
                        if (lam < 1e-4)
                          illegalels.SetBit(i.Nr1());
 

                        /*
                          (*testout) << i << ": ";
                          for (j = 1; j <= el.GetNP(); j++)
                          (*testout) << el.PNum(j) << " ";
                          (*testout) << endl;
                        */
                      }
                    else
                      mesh[i].Flags().badel = 0;
                  }
                cout << "wrongels = " << wrongels << endl;
              }
            while (wrongels && cnttrials > 0);

            mesh.CalcSurfacesOfNode();
            MeshingParameters dummymp;
            mesh.ImproveMeshJacobian (dummymp, OPT_WORSTCASE);        
          
            facok = factry;
            for (PointIndex pi : mesh.Points().Range())
              can[pi] = mesh[pi];
          }
      }


      
    for (ElementIndex i : T_Range<ElementIndex>(ne))
      {
        if (illegalels.Test(i.Nr1()))
          {
            cout << "illegal element: " << i.Nr1() << endl;
            mesh[i].Flags().badel = 1;
          }
        else
          mesh[i].Flags().badel = 0;
      }
  
    /*
      if (cnttrials <= 0)
      {
      cerr << "ERROR: Sorry, illegal elements:" << endl;
      }
    */
  }

}
