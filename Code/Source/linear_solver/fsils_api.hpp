// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fils_struct.hpp"

#include "consts.h"
#include <array>

#ifndef FILS_API_H
#define FILS_API_H

namespace svmp {
struct RankOneTerm;
}

namespace fsi_linear_solver {

/// @todo[michelebucelli] Most if not all the functions below would fit well as
///   methods of the FSILS_lhsType class.

/// @brief Create the face of a Dirichlet or Neumann boundary condition in the
/// linear system.
///
/// 'Val' is stored in free_component_mask for a Dirichlet face and in
/// unit_pressure_load for a Neumann face, summed over the processes that share
/// the face. For a Neumann face, flowrate_derivative is set to
/// unit_pressure_load.
///
/// @param[in,out] lhs The left-hand side of the linear system. Only
///   lhs.face[faIn] is modified.
/// @param[in] faIn The index of the face in lhs.face.
/// @param[in] BC_type The type of the boundary condition.
/// @param[in] gNodes The mesh indices of the nodes of the face.
/// @param[in] Val The values at the nodes of the face, nodes ordered as in
///   'gNodes'. Its number of rows is the number of components per node, and
///   its number of columns is the number of nodes of the face on this process.
void fsils_bc_create(FSILS_lhsType &lhs, int faIn, BcType BC_type,
                     const Vector<int> &gNodes, const Array<double> &Val);

/// @brief Create a Dirichlet or Neumann face from values already summed
/// at shared nodes. No communication is performed.
///
/// @param[in] face_is_shared True if more than one process has nodes on
///   the face. All processes must supply the same value.
void fsils_bc_create_from_assembled_values(FSILS_lhsType &lhs, int faIn, BcType BC_type,
                                           const Vector<int> &gNodes, const Array<double> &Val,
                                           bool face_is_shared);

/// @brief Create the face of a Dirichlet or Neumann boundary condition in the
/// linear system, with all its nodal values equal to zero.
///
/// For a Dirichlet face, this constrains every component of every node.
///
/// @param[in,out] lhs The left-hand side of the linear system. Only
///   lhs.face[faIn] is modified.
/// @param[in] faIn The index of the face in lhs.face.
/// @param[in] dof The number of components per node.
/// @param[in] BC_type The type of the boundary condition.
/// @param[in] gNodes The mesh indices of the nodes of the face on this
///   process. Its size is the number of those nodes.
void fsils_bc_create(FSILS_lhsType &lhs, int faIn, int dof, BcType BC_type,
                     const Vector<int> &gNodes);

void fsils_bc_free(FSILS_lhsType& lhs, int faIn);

/// @brief Update the two vectors of the coupling operator of a Neumann face.
///
/// The caller must sum both wall vectors over the processes that share the
/// face. The first replaces lhs.face[faIn].unit_pressure_load. The second
/// replaces lhs.face[faIn].flowrate_derivative at the nodes that this
/// process owns, including any cap entries.
///
/// @param[in,out] lhs The left-hand side of the linear system. Only
///   lhs.face[faIn] is modified.
/// @param[in] faIn The index of the face in lhs.face.
/// @param[in] term The two vectors in local mesh numbering. The left factor
///   is the integral over the face of N_a * n, for each face node a
///   (N_a: shape function, n: normal). Its size and node order are those
///   of the values that the face was created with. The right factor is the
///   derivative of the flow rate with respect to the nodal velocities.
///   Its columns follow term.right_nodes. Repeated entries are kept
///   separately and contribute additively.
void fsils_bc_update(FSILS_lhsType &lhs, int faIn, const svmp::RankOneTerm &term);

/// @brief Sum the values at each listed node over the processes that share it.
///
/// Does nothing if is_shared is false. Otherwise every process must
/// participate, including those with no listed nodes.
///
/// @param[in] lhs Supplies the node mapping and communication data.
/// @param[in] gNodes The local mesh indices of the face nodes.
/// @param[in] is_shared True on all processes if more than one process
///   has nodes of the face, false on all processes otherwise.
/// @param[in,out] values One column per node in the order of gNodes.
///   Any trailing columns are left unchanged.
void sum_nodal_values_over_processes(const FSILS_lhsType &lhs,
                                     const Vector<int> &gNodes,
                                     bool is_shared,
                                     Array<double> &values);

void fsils_commus(const FSILS_lhsType& lhs, Vector<double>& R); 

void fsils_commuv(const FSILS_lhsType& lhs, const int dof, Array<double>& R);

double fsils_cpu_t();

void fsils_ls_create(FSILS_lsType& ls, LinearSolverType LS_type, double relTol = consts::double_inf, 
  double absTol = consts::double_inf, int maxItr = consts::int_inf, int dimKry = consts::int_inf, 
  std::array<double,2> relTolIn = {}, std::array<double,2> absTolIn = {}, std::array<int,2> maxItrIn = {});

void fsils_solve(FSILS_lhsType& lhs, FSILS_lsType& ls, const int dof, Array<double>& Ri, Array<double>& Val,
    const consts::PreconditionerType prec, const Vector<int>& incL, const Vector<double>& res);

};

#endif


