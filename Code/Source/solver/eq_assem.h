// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef EQ_ASSEM_H 
#define EQ_ASSEM_H 

#include "ComMod.h"
#include "SolutionStates.h"
#include "Simulation.h"

namespace eq_assem {

void b_assem_neu_bc(ComMod& com_mod, const faceType& lFa, const Vector<double>& hg, const SolutionStates& solutions);

void b_neu_folw_p(ComMod& com_mod, const bcType& lBc, const faceType& lFa, const Vector<double>& hg, const SolutionStates& solutions);

/// @brief Update the vectors that the linear solver uses for the tangent
/// contribution of a resistance or coupled boundary condition, so that they
/// follow the deformed geometry under a follower pressure load.
///
/// Computes the integral over the face of N_a * n for each node a, where N_a
/// is the shape function of the node and n is the normal (see Brown et al.
/// 2024, Eq. 56), in two configurations:
/// - as unit_pressure_load, in the intermediate configuration of the
///   generalized-alpha method, where the residual of the follower pressure
///   load is assembled;
/// - as flowrate_derivative, in the configuration at the end of the time
///   step: it is the derivative of the flow rate with respect to the nodal
///   velocities.
///
/// The flow rate of a struct equation coupled to svZeroD is integrated on
/// the deformed face, so it also depends on the nodal displacements. Its
/// derivative with respect to them, with the velocity held fixed, is added to
/// flowrate_derivative multiplied by beta*dt/gamma: the ratio between the
/// changes of displacement and velocity that an increment of the unknown
/// produces. This is currently not supported for ustruct or svOneD (struct
/// cannot currently be coupled to svOneD).
///
/// For a shared face, every process must participate in summing both vectors,
/// including processes without nodes of the face. The caller allocates both
/// arrays with com_mod.nsd rows and at least lFa.nNo columns. Only the first
/// lFa.nNo columns are written, in the order of lFa.gN.
///
/// @param[in] com_mod The simulation data.
/// @param[in] lBc The boundary condition.
/// @param[in] lFa The face of the boundary condition.
/// @param[in] solutions The solution states, from which the displacement and
///   the velocity are read.
/// @param[out] unit_pressure_load_on_face_nodes The unit pressure load.
/// @param[out] flowrate_derivative_on_face_nodes The derivative of the flow
///   rate through the face, excluding any cap contribution.
void fsi_ls_upd(const ComMod& com_mod, const bcType& lBc, const faceType& lFa,
                const SolutionStates& solutions, Array<double>& unit_pressure_load_on_face_nodes,
                Array<double>& flowrate_derivative_on_face_nodes);

void global_eq_assem(ComMod& com_mod, CepMod& cep_mod, const mshType& lM, const SolutionStates& solutions);

};

#endif

