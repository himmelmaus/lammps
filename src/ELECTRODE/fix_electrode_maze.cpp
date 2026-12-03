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
   Contributing authors: Elspeth K Smith (RUB)
------------------------------------------------------------------------- */

#include "fix_electrode_maze.h"

#include "angle.h"
#include "atom.h"
#include "atom_vec.h"
#include "bond.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "fix_respa.h"
#include "force.h"
#include "group.h"
#include "label_map.h"
#include "math_const.h"
#include "memory.h"
#include "modify.h"
#include "molecule.h"
#include "respa.h"
#include "update.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;
using namespace MathConst;

static constexpr double SMALL = 1e-16;

/* ---------------------------------------------------------------------- */

FixElectrodeMaze::FixElectrodeMaze(LAMMPS *lmp, int narg, char **arg) : 
  Fix(lmp, narg, arg), xold(nullptr)
{
  x = atom->x;
  memory->create(xold, atom->nmax, 3, "FixElectrodeMaze:x");
  atom->add_callback(0);

  first_step = 1;

  nlocal = atom->nlocal;
  initialize_sp();
}

FixElectrodeMaze::~FixElectrodeMaze(LAMMPS *lmp, int narg, char **arg) {
  atom->delete_callback(id, 0);
  memory->destroy(xold);
}

int FixElectrodeMaze::setmask()
{
  int mask = 0;
  mask |= PRE_NEIGHBOR;
  mask |= PRE_FORCE;
  mask |= END_OF_STEP;
}

void ElectrodeMaze::setup(const std::unordered_map<tagint, int> &tag_ids, class Pair *fix_pair,
                            class NeighList *fix_neighlist)
{
  pair = fix_pair;
  cutsq = pair->cutsq;
  list = fix_neighlist;

  double *mass = atom->mass
  for (int i = 0; i < atom->nlocal; i++) {
    if ((atom->mask[i] & groupbit) && mass[i] > SMALL) {
      error->all(FLERR, "Fix {}: Atom {} mass too large for shell particle (Max {})", style, atom->tag[i], SMALL);
    }
  }
}

void FixElectrodeMaze::pre_force()
{

  int i, j, ii, jj, inum, jnum, itype, jtype;
  double xtmp, ytmp, ztmp, delx, dely, delz, fpair;
  int *ilist, *jlist, *numneigh, **firstneigh;

  double **x = atom->x;
  double **v = atom->v;
  double **f = atom->f;

  int *type = atom->type;
  int nlocal = atom->nlocal;

  inum = list->inum;
  ilist = list->ilist;
  numneigh = list->numneigh;
  firstneigh = list->firstneigh;

  for (int i = 0; i < nlocal; i++) {
    if (atom->mask[i] & groupbit) {

    }
  }
}

void FixElectrodeMaze::end_of_step() {

}

void FixElectrodeMaze::initialize_sp()
{
  for (i = 0; i < nlocal; i++) {
    for (j = 0; j < 3; j++) { 
      sp[i][j] = xold[i][j]; 
    }
  }
}

int FixElectrodeMaze::pack_forward_comm(int n, int *list, double **buf, int /*pbc_flag*/,
                                        int * /*pbc*/)
{
  int m = 0;
  for (int i = 0; i < n; i++) {
    const int j = list[i];
    buf[m++] = atom->x[j];
  }
  return m;
}

/* ---------------------------------------------------------------------- */

void FixElectrodeMaze::unpack_forward_comm(int n, int first, double **buf)
{
  const int last = first + n;
  for (int i = first, m = 0; i < last; i++) atom->x[i] = buf[m++];
}

double FixElectrodeMaze::memory_usage()
{
  int nmax = atom->nmax;
  double bytes = 0.0;
  bytes += nmax * 3 * sizeof(double);
  return bytes;
}

void FixElectrodeMaze::grow_arrays(int nmax)
{
  memory->grow(xold, nmax, 3, "FixElectrodeMaze:xold");
}

void FixElectrodeMaze::copy_arrays(int i, int j, int delflag)
{
  memcpy(xold[j], xold[i], sizeof(double) * 3);
}

void FixElectrodeMaze::set_arrays(int i)
{
  memset(xold[i], 0, sizeof(double) * 3);
}

int FixElectrodeMaze::pack_exchange(int i, double *buf)
{
  int m = 0;
  buf[m++] = xold[i][0];
  buf[m++] = xold[i][1];
  buf[m++] = xold[i][2];

  return m;
}

int FixElectrodeMaze::unpack_exchange(int nlocal, double *buf)
{
  int m = 0;
  xold[nlocal][0] = buf[m++];
  xold[nlocal][1] = buf[m++];
  xold[nlocal][2] = buf[m++];

  return m;
}
