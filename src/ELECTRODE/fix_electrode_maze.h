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

#ifdef FIX_CLASS

// clang-format off
FixStyle(electrode/maze, FixElectrodeMaze);
// clang-format on

#else

#ifndef LMP_FIX_ELECTRODE_MAZE_H
#define LMP_FIX_ELECTRODE_MAZE_H

#include "fix.h"

namespace LAMMPS_NS {

class FixElectrodeMaze : public Fix {

   public:
      FixElectrodeMaze(class LAMMPS *, int, char **);
      ~FixElectrodeMaze() override;
      int setmask() override;
      void init() override;
      void setup(int) override;
      void pre_neighbor() override;
      void pre_force(int) override;
      void end_of_step(int) override;

   protected:
      virtual void initialise_sp();

      double **x, **v, **f;     // local ptrs to atom class quantities
      double **ftmp, **vtmp;    // pointers to temporary arrays for f,v

      double *mass, *rmass;
      int *type;
      int nlocal;

      int first_step;

      double **sp; // intermediate values for shell positions

      class Pair *pair;
      class NeighList *list;

}

}

#endif
#endif