// clang-format off
/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing author: (Anthropic/Claude Code)
------------------------------------------------------------------------- */

#include "compute_rdf_velocity.h"

#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "group.h"
#include "math_const.h"
#include "memory.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "pair.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace MathConst;

/* ---------------------------------------------------------------------- */

ComputeRDFVelocity::ComputeRDFVelocity(LAMMPS *lmp, int narg, char **arg) :
  Compute(lmp, narg, arg),
  rdfpair(nullptr), nrdfpair(nullptr), ilo(nullptr), ihi(nullptr),
  jlo(nullptr), jhi(nullptr), hist(nullptr), histall(nullptr),
  typecount(nullptr), icount(nullptr), jcount(nullptr), duplicates(nullptr),
  typecount_v(nullptr), typecount_v_all(nullptr),
  icount_v(nullptr), icount_v_all(nullptr)
{
  if (narg < 6) utils::missing_cmd_args(FLERR, "compute rdf/velocity", error);

  array_flag = 1;
  extarray = 0;

  nbin_r = utils::inumeric(FLERR, arg[3], false, lmp);
  if (nbin_r < 1)
    error->all(FLERR, 3, "Number of radial bins for compute rdf/velocity must be > 0");

  nbin_v = utils::inumeric(FLERR, arg[4], false, lmp);
  if (nbin_v < 1)
    error->all(FLERR, 4, "Number of velocity bins for compute rdf/velocity must be > 0");

  vmax = utils::numeric(FLERR, arg[5], false, lmp);
  if (vmax <= 0.0)
    error->all(FLERR, 5, "Maximum velocity for compute rdf/velocity must be > 0");

  delv = vmax / nbin_v;
  delvinv = 1.0 / delv;

  // optional args
  // nargpair = # of pairwise args, starting at iarg = 6

  cutflag = 0;

  int iarg;
  for (iarg = 6; iarg < narg; iarg++)
    if (strcmp(arg[iarg], "cutoff") == 0) break;

  int nargpair = iarg - 6;

  while (iarg < narg) {
    if (strcmp(arg[iarg], "cutoff") == 0) {
      if (iarg + 2 > narg)
        utils::missing_cmd_args(FLERR, "compute rdf/velocity cutoff", error);
      if (neighbor->style == Neighbor::MULTI)
        error->all(FLERR, iarg,
                   "Compute rdf/velocity with custom cutoff requires neighbor style 'bin' or 'nsq'");
      cutoff_user = utils::numeric(FLERR, arg[iarg + 1], false, lmp);
      if (cutoff_user <= 0.0)
        cutflag = 0;
      else
        cutflag = 1;
      iarg += 2;
    } else
      error->all(FLERR, iarg, "Unknown compute rdf/velocity keyword {}", arg[iarg]);
  }

  // pairwise args

  if (nargpair == 0) {
    npairs = 1;
  } else {
    if (nargpair % 2)
      error->all(FLERR, 6, "Must provide atom types in pairs for compute rdf/velocity command");
    npairs = nargpair / 2;
  }

  size_array_rows = nbin_r * nbin_v;
  size_array_cols = 2 + 2 * npairs;

  int ntypes = atom->ntypes;
  memory->create(rdfpair, npairs, ntypes + 1, ntypes + 1, "rdf/velocity:rdfpair");
  memory->create(nrdfpair, ntypes + 1, ntypes + 1, "rdf/velocity:nrdfpair");
  ilo = new int[npairs];
  ihi = new int[npairs];
  jlo = new int[npairs];
  jhi = new int[npairs];

  if (!nargpair) {
    ilo[0] = 1;
    ihi[0] = ntypes;
    jlo[0] = 1;
    jhi[0] = ntypes;
  } else {
    iarg = 6;
    for (int ipair = 0; ipair < npairs; ipair++) {
      utils::bounds_typelabel(FLERR, arg[iarg], 1, atom->ntypes,
                              ilo[ipair], ihi[ipair], lmp, Atom::ATOM);
      utils::bounds_typelabel(FLERR, arg[iarg + 1], 1, atom->ntypes,
                              jlo[ipair], jhi[ipair], lmp, Atom::ATOM);

      // no canonicalization: pairs stored as user specified
      // first type is always the central atom (whose speed is binned)

      // check for partial overlap between itype and jtype ranges
      // allowed: no overlap, or identical ranges
      // forbidden: partial overlap (normalization would be velocity-dependent)

      int overlap_lo = MAX(ilo[ipair], jlo[ipair]);
      int overlap_hi = MIN(ihi[ipair], jhi[ipair]);
      bool has_overlap = (overlap_lo <= overlap_hi);
      bool identical = (ilo[ipair] == jlo[ipair]) && (ihi[ipair] == jhi[ipair]);

      if (has_overlap && !identical)
        error->all(FLERR, iarg,
                   "Compute rdf/velocity does not support partially overlapping "
                   "type ranges (itype {}-{} and jtype {}-{} partially overlap)",
                   ilo[ipair], ihi[ipair], jlo[ipair], jhi[ipair]);

      iarg += 2;
    }
  }

  int i, j;
  for (i = 1; i <= ntypes; i++)
    for (j = 1; j <= ntypes; j++) nrdfpair[i][j] = 0;

  int ihisto;
  for (int m = 0; m < npairs; m++)
    for (i = ilo[m]; i <= ihi[m]; i++)
      for (j = jlo[m]; j <= jhi[m]; j++) {
        ihisto = nrdfpair[i][j]++;
        rdfpair[ihisto][i][j] = m;
      }

  memory->create(hist, npairs, nbin_r * nbin_v, "rdf/velocity:hist");
  memory->create(histall, npairs, nbin_r * nbin_v, "rdf/velocity:histall");
  memory->create(array, nbin_r * nbin_v, 2 + 2 * npairs, "rdf/velocity:array");
  typecount = new int[ntypes + 1];
  icount = new int[npairs];
  jcount = new int[npairs];
  duplicates = new int[npairs];

  // velocity-binned central atom counts
  typecount_v = new int[(ntypes + 1) * nbin_v];
  typecount_v_all = new int[(ntypes + 1) * nbin_v];
  memory->create(icount_v, npairs, nbin_v, "rdf/velocity:icount_v");
  memory->create(icount_v_all, npairs, nbin_v, "rdf/velocity:icount_v_all");

  dynamic = 0;
  natoms_old = 0;
}

/* ---------------------------------------------------------------------- */

ComputeRDFVelocity::~ComputeRDFVelocity()
{
  memory->destroy(rdfpair);
  memory->destroy(nrdfpair);
  delete[] ilo;
  delete[] ihi;
  delete[] jlo;
  delete[] jhi;
  memory->destroy(hist);
  memory->destroy(histall);
  memory->destroy(array);
  delete[] typecount;
  delete[] icount;
  delete[] jcount;
  delete[] duplicates;
  delete[] typecount_v;
  delete[] typecount_v_all;
  memory->destroy(icount_v);
  memory->destroy(icount_v_all);
}

/* ---------------------------------------------------------------------- */

void ComputeRDFVelocity::init()
{
  const double skin = neighbor->skin;

  if (!force->pair && !cutflag)
    error->all(FLERR, Error::NOLASTLINE,
               "Compute rdf/velocity requires a pair style or an explicit cutoff");

  if (!comm->ghost_velocity)
    error->all(FLERR, Error::NOLASTLINE,
               "Compute rdf/velocity requires ghost atoms store velocity - "
               "use comm_modify vel yes");

  if (cutflag) {
    mycutneigh = cutoff_user + skin;

    double cutghost;
    if (force->pair)
      cutghost = MAX(force->pair->cutforce + skin, comm->cutghostuser);
    else
      cutghost = comm->cutghostuser;

    if (mycutneigh > cutghost)
      error->all(FLERR, Error::NOLASTLINE,
                 "Compute rdf/velocity cutoff plus skin {} exceeds ghost atom "
                 "range {} - use comm_modify cutoff command to increase it",
                 mycutneigh, cutghost);

    delr = cutoff_user / nbin_r;
  } else
    delr = force->pair->cutforce / nbin_r;

  delrinv = 1.0 / delr;

  // set r and v coordinate columns of output array

  for (int ir = 0; ir < nbin_r; ir++)
    for (int iv = 0; iv < nbin_v; iv++) {
      int row = ir * nbin_v + iv;
      array[row][0] = (ir + 0.5) * delr;
      array[row][1] = (iv + 0.5) * delv;
    }

  // initialize normalization, finite size correction, and changing atom counts

  natoms_old = atom->natoms;
  dynamic = group->dynamic[igroup];
  if (dynamic_user) dynamic = 1;
  init_norm();

  // need an occasional half neighbor list

  auto *req = neighbor->add_request(this, NeighConst::REQ_OCCASIONAL);
  if (cutflag) {
    if (neighbor->style == Neighbor::MULTI)
      error->all(FLERR, Error::NOLASTLINE,
                 "Compute rdf/velocity with custom cutoff requires "
                 "neighbor style 'bin' or 'nsq'");
    req->set_cutoff(mycutneigh);
  }
}

/* ---------------------------------------------------------------------- */

void ComputeRDFVelocity::init_list(int /*id*/, NeighList *ptr)
{
  list = ptr;
}

/* ---------------------------------------------------------------------- */

void ComputeRDFVelocity::init_norm()
{
  int i, j, m;

  // count atoms of each type that are also in group

  const int nlocal = atom->nlocal;
  const int ntypes = atom->ntypes;
  const int *const mask = atom->mask;
  const int *const type = atom->type;

  for (i = 1; i <= ntypes; i++) typecount[i] = 0;
  for (i = 0; i < nlocal; i++)
    if (mask[i] & groupbit) typecount[type[i]]++;

  // icount = # of I atoms participating in I,J pairs for each histogram
  // jcount = # of J atoms participating in I,J pairs for each histogram
  // duplicates = # of atoms in both groups I and J for each histogram

  for (m = 0; m < npairs; m++) {
    icount[m] = 0;
    for (i = ilo[m]; i <= ihi[m]; i++) icount[m] += typecount[i];
    jcount[m] = 0;
    for (i = jlo[m]; i <= jhi[m]; i++) jcount[m] += typecount[i];
    duplicates[m] = 0;
    for (i = ilo[m]; i <= ihi[m]; i++)
      for (j = jlo[m]; j <= jhi[m]; j++)
        if (i == j) duplicates[m] += typecount[i];
  }

  int *scratch = new int[npairs];
  MPI_Allreduce(icount, scratch, npairs, MPI_INT, MPI_SUM, world);
  for (i = 0; i < npairs; i++) icount[i] = scratch[i];
  MPI_Allreduce(jcount, scratch, npairs, MPI_INT, MPI_SUM, world);
  for (i = 0; i < npairs; i++) jcount[i] = scratch[i];
  MPI_Allreduce(duplicates, scratch, npairs, MPI_INT, MPI_SUM, world);
  for (i = 0; i < npairs; i++) duplicates[i] = scratch[i];
  delete[] scratch;
}

/* ---------------------------------------------------------------------- */

void ComputeRDFVelocity::compute_array()
{
  int i, j, m, ii, jj, inum, jnum, itype, jtype, ipair, jpair;
  int ibin_r, ibin_vi, ibin_vj, ihisto;
  double xtmp, ytmp, ztmp, delx, dely, delz, r;
  double speed_i, speed_j;
  int *ilist, *jlist, *numneigh, **firstneigh;
  double factor_lj, factor_coul;

  if (natoms_old != atom->natoms) {
    dynamic = 1;
    natoms_old = atom->natoms;
  }

  if (dynamic) init_norm();

  invoked_array = update->ntimestep;

  // invoke half neighbor list (will copy or build if necessary)

  neighbor->build_one(list);

  inum = list->inum;
  ilist = list->ilist;
  numneigh = list->numneigh;
  firstneigh = list->firstneigh;

  // zero the histogram counts

  for (i = 0; i < npairs; i++)
    for (j = 0; j < nbin_r * nbin_v; j++) hist[i][j] = 0.0;

  double **x = atom->x;
  double **v = atom->v;
  int *type = atom->type;
  int *mask = atom->mask;
  int nlocal = atom->nlocal;
  int ntypes = atom->ntypes;

  double *special_coul = force->special_coul;
  double *special_lj = force->special_lj;
  int newton_pair = force->newton_pair;

  // Step 1: count central atoms per type per velocity bin (local)

  for (i = 0; i < (ntypes + 1) * nbin_v; i++) typecount_v[i] = 0;

  for (i = 0; i < nlocal; i++) {
    if (!(mask[i] & groupbit)) continue;
    speed_i = sqrt(v[i][0] * v[i][0] + v[i][1] * v[i][1] + v[i][2] * v[i][2]);
    ibin_vi = static_cast<int>(speed_i * delvinv);
    if (ibin_vi >= nbin_v) ibin_vi = nbin_v - 1;    // overflow bin
    typecount_v[type[i] * nbin_v + ibin_vi]++;
  }

  // MPI reduce typecount_v

  MPI_Allreduce(typecount_v, typecount_v_all, (ntypes + 1) * nbin_v,
                MPI_INT, MPI_SUM, world);

  // sum into icount_v[m][iv] using ilo/ihi type ranges

  for (m = 0; m < npairs; m++)
    for (int iv = 0; iv < nbin_v; iv++) {
      icount_v[m][iv] = 0;
      for (int it = ilo[m]; it <= ihi[m]; it++)
        icount_v[m][iv] += typecount_v_all[it * nbin_v + iv];
    }

  // no need to MPI reduce icount_v since it's derived from already-reduced data

  // Step 2: tally the velocity-resolved RDF
  // both atom i and j must be in group
  // itype,jtype must have been specified by user
  // tally I,J pair each time I is central atom and each time J is central
  // use the central atom's speed for velocity binning

  for (ii = 0; ii < inum; ii++) {
    i = ilist[ii];
    if (!(mask[i] & groupbit)) continue;
    xtmp = x[i][0];
    ytmp = x[i][1];
    ztmp = x[i][2];
    itype = type[i];
    jlist = firstneigh[i];
    jnum = numneigh[i];

    // precompute speed of atom i

    speed_i = sqrt(v[i][0] * v[i][0] + v[i][1] * v[i][1] + v[i][2] * v[i][2]);
    ibin_vi = static_cast<int>(speed_i * delvinv);
    if (ibin_vi >= nbin_v) ibin_vi = nbin_v - 1;    // overflow bin

    for (jj = 0; jj < jnum; jj++) {
      j = jlist[jj];
      factor_lj = special_lj[sbmask(j)];
      factor_coul = special_coul[sbmask(j)];
      j &= NEIGHMASK;

      if (factor_lj == 0.0 && factor_coul == 0.0) continue;

      if (!(mask[j] & groupbit)) continue;
      jtype = type[j];
      ipair = nrdfpair[itype][jtype];
      jpair = nrdfpair[jtype][itype];
      if (!ipair && !jpair) continue;

      delx = xtmp - x[j][0];
      dely = ytmp - x[j][1];
      delz = ztmp - x[j][2];
      r = sqrt(delx * delx + dely * dely + delz * delz);
      ibin_r = static_cast<int>(r * delrinv);
      if (ibin_r >= nbin_r) continue;

      // i-as-central tally: use atom i's speed

      if (ipair) {
        int flat_bin = ibin_r * nbin_v + ibin_vi;
        for (ihisto = 0; ihisto < ipair; ihisto++) {
          m = rdfpair[ihisto][itype][jtype];
          hist[m][flat_bin] += 1.0;
        }
      }

      // j-as-central tally (Newton's 3rd law): use atom j's speed

      if (jpair && (newton_pair || j < nlocal)) {
        speed_j = sqrt(v[j][0] * v[j][0] + v[j][1] * v[j][1] + v[j][2] * v[j][2]);
        ibin_vj = static_cast<int>(speed_j * delvinv);
        if (ibin_vj >= nbin_v) ibin_vj = nbin_v - 1;    // overflow bin

        int flat_bin = ibin_r * nbin_v + ibin_vj;
        for (ihisto = 0; ihisto < jpair; ihisto++) {
          m = rdfpair[ihisto][jtype][itype];
          hist[m][flat_bin] += 1.0;
        }
      }
    }
  }

  // sum histograms across procs

  MPI_Allreduce(hist[0], histall[0], npairs * nbin_r * nbin_v,
                MPI_DOUBLE, MPI_SUM, world);

  // convert counts to g(r|v) and coord(r|v) and copy into output array
  // normfac is velocity-independent (no partial overlap allowed)
  // icount_v[m][iv] provides per-velocity central atom counts
  // coord(r|v) accumulates independently per velocity slice

  double constant, vfrac, gr, ncoord, rlower, rupper, normfac;

  if (domain->dimension == 3) {
    constant = 4.0 * MY_PI / (3.0 * domain->xprd * domain->yprd * domain->zprd);

    for (m = 0; m < npairs; m++) {
      normfac = (icount[m] > 0)
          ? static_cast<double>(jcount[m]) - static_cast<double>(duplicates[m]) / icount[m]
          : 0.0;

      for (int iv = 0; iv < nbin_v; iv++) {
        ncoord = 0.0;
        for (int ir = 0; ir < nbin_r; ir++) {
          int row = ir * nbin_v + iv;
          int flat_bin = ir * nbin_v + iv;
          rlower = ir * delr;
          rupper = (ir + 1) * delr;
          vfrac = constant * (rupper * rupper * rupper - rlower * rlower * rlower);
          gr = 0.0;
          if (vfrac * normfac != 0.0 && icount_v[m][iv] != 0) {
            gr = histall[m][flat_bin] / (vfrac * normfac * icount_v[m][iv]);
            ncoord += gr * vfrac * normfac;
          }
          array[row][2 + 2 * m] = gr;
          array[row][3 + 2 * m] = ncoord;
        }
      }
    }

  } else {
    constant = MY_PI / (domain->xprd * domain->yprd);

    for (m = 0; m < npairs; m++) {
      normfac = (icount[m] > 0)
          ? static_cast<double>(jcount[m]) - static_cast<double>(duplicates[m]) / icount[m]
          : 0.0;

      for (int iv = 0; iv < nbin_v; iv++) {
        ncoord = 0.0;
        for (int ir = 0; ir < nbin_r; ir++) {
          int row = ir * nbin_v + iv;
          int flat_bin = ir * nbin_v + iv;
          rlower = ir * delr;
          rupper = (ir + 1) * delr;
          vfrac = constant * (rupper * rupper - rlower * rlower);
          gr = 0.0;
          if (vfrac * normfac != 0.0 && icount_v[m][iv] != 0) {
            gr = histall[m][flat_bin] / (vfrac * normfac * icount_v[m][iv]);
            ncoord += gr * vfrac * normfac;
          }
          array[row][2 + 2 * m] = gr;
          array[row][3 + 2 * m] = ncoord;
        }
      }
    }
  }
}
