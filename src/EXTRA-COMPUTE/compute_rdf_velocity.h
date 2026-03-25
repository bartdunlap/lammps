/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

#ifdef COMPUTE_CLASS
// clang-format off
ComputeStyle(rdf/velocity,ComputeRDFVelocity);
// clang-format on
#else

#ifndef LMP_COMPUTE_RDF_VELOCITY_H
#define LMP_COMPUTE_RDF_VELOCITY_H

#include "compute.h"

namespace LAMMPS_NS {

class ComputeRDFVelocity : public Compute {
 public:
  ComputeRDFVelocity(class LAMMPS *, int, char **);
  ~ComputeRDFVelocity() override;
  void init() override;
  void init_list(int, class NeighList *) override;
  void compute_array() override;

 private:
  int nbin_r;              // # of radial bins
  int nbin_v;              // # of velocity bins
  int cutflag;             // user cutoff flag
  int npairs;              // # of rdf pairs
  double delr, delrinv;    // radial bin width and its inverse
  double delv, delvinv;    // velocity bin width and its inverse
  double vmax;             // max velocity for binning
  double cutoff_user;      // user-specified cutoff
  double mycutneigh;       // user-specified cutoff + neighbor skin
  int ***rdfpair;          // map 2 type pair to rdf pair for each histo
  int **nrdfpair;          // # of histograms for each type pair
  int *ilo, *ihi, *jlo, *jhi;
  double **hist;           // histogram bins [npairs][nbin_r * nbin_v]
  double **histall;        // summed histogram bins across all procs

  int *typecount;
  int *icount, *jcount;
  int *duplicates;

  int *typecount_v;        // per-type per-velocity-bin counts (scratch)
  int *typecount_v_all;    // MPI-reduced version
  int **icount_v;          // per-histogram per-velocity-bin i-type counts
  int **icount_v_all;      // MPI-reduced version

  class NeighList *list;   // half neighbor list
  void init_norm();
  bigint natoms_old;
};

}    // namespace LAMMPS_NS

#endif
#endif
