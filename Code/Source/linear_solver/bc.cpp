// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "fsils_api.hpp"
#include "fils_struct.hpp"
#include "RankOneTerms.h"

#include <optional>
#include <vector>

namespace fsi_linear_solver {

namespace {

/// @brief Convert the mesh indices of nodes to linear solver indices.
///
/// @param[in] lhs The left-hand side of the linear system.
/// @param[in] gNodes The mesh indices of the nodes.
///
/// @return The linear solver indices of the nodes.
Vector<int> linear_solver_node_indices(const FSILS_lhsType &lhs,
                                       const Vector<int> &gNodes) {
  Vector<int> node_indices(gNodes.size());

  for (int a = 0; a < gNodes.size(); a++) {
    node_indices(a) = lhs.map(gNodes(a));
  }

  return node_indices;
}

/// @brief Tell whether more than one process has nodes of a face.
///
/// Every process has to make this call.
///
/// @param[in] lhs The left-hand side of the linear system.
/// @param[in] nNo The number of nodes of the face on this process.
///
/// @return True if more than one process has nodes of the face.
bool is_shared_between_processes(const FSILS_lhsType &lhs, int nNo) {
  if (lhs.commu.nTasks == 1) {
    return false;
  }

  // 1 if this process has nodes of the face, 0 otherwise. Its sum over the
  // processes is the number of processes that have nodes of the face.
  const int has_nodes = nNo != 0 ? 1 : 0;
  int num_processes_with_nodes;

  MPI_Allreduce(&has_nodes, &num_processes_with_nodes, 1, cm_mod::mpint,
                MPI_SUM, lhs.commu.comm);

  return num_processes_with_nodes > 1;
}

} // namespace

void sum_nodal_values_over_processes(const FSILS_lhsType &lhs,
                                     const Vector<int> &gNodes,
                                     bool is_shared,
                                     Array<double> &values) {
  if (!is_shared) {
    return;
  }

  const int dof = values.nrows();
  Array<double> v(dof, lhs.nNo);

  for (int a = 0; a < gNodes.size(); a++) {
    const int Ac = lhs.map(gNodes(a));
    for (int i = 0; i < dof; i++) {
      v(i, Ac) = values(i, a);
    }
  }

  fsils_commuv(lhs, dof, v);

  for (int a = 0; a < gNodes.size(); a++) {
    const int Ac = lhs.map(gNodes(a));
    for (int i = 0; i < dof; i++) {
      values(i, a) = v(i, Ac);
    }
  }
}

namespace {

/// @brief Replace the flow rate derivative with the columns this process owns.
///
/// @param[in] lhs The left-hand side that the face belongs to.
/// @param[in,out] face The face, whose flowrate_derivative_node_indices,
///   flowrate_derivative and scaled_flowrate_derivative are replaced.
/// @param[in] node_indices The linear solver index of the node of each column
///   of 'values'.
/// @param[in] values The values at those nodes (face.dof x the number of
///   nodes).
void set_owned_flowrate_derivative(const FSILS_lhsType &lhs,
                                   FSILS_faceType &face,
                                   const Vector<int> &node_indices,
                                   const Array<double> &values) {
  // Columns of 'values' whose node this process owns. Those are the nodes
  // that the linear solver numbers first.
  std::vector<int> owned_columns;

  for (int a = 0; a < values.ncols(); a++) {
    if (node_indices(a) < lhs.mynNo) {
      owned_columns.push_back(a);
    }
  }

  const int count = owned_columns.size();
  face.flowrate_derivative_node_indices.resize(count);
  face.flowrate_derivative.resize(face.dof, count);
  face.scaled_flowrate_derivative.resize(face.dof, count);

  for (int b = 0; b < count; b++) {
    const int a = owned_columns[b];
    face.flowrate_derivative_node_indices(b) = node_indices(a);
    face.flowrate_derivative.set_col(b, values.col(a));
  }
}

void create_face(FSILS_lhsType &lhs, int faIn, BcType BC_type,
                 const Vector<int> &gNodes, const Array<double> &Val,
                 std::optional<bool> face_is_shared) {
  using namespace consts;

  // Number of components per node
  const int dof = Val.nrows();

  // Number of nodes of the face on this process
  const int nNo = Val.ncols();

#define n_debug_fsils_bc_create
#ifdef debug_fsils_bc_create
  DebugMsg dmsg(__func__, lhs.commu.task);
  dmsg.banner();
  dmsg << "lhs.nNo: " << lhs.nNo;
  dmsg << "lhs.nFaces: " << lhs.nFaces;
  dmsg << "faIn: " << faIn;
  dmsg << "nNo: " << nNo;
  dmsg << "dof: " << dof;
  dmsg << "BC_type: " << BC_type;
  dmsg << "Val.size(): " << Val.size();
  dmsg << "Val.nrows: " << Val.nrows_;
  dmsg << "Val.ncols: " << Val.ncols_;
#endif

  if (faIn >= lhs.nFaces) {
    throw std::runtime_error(
        "FSILS: faIn is exceeding lhs structure maximum number of faces (" +
        std::to_string(lhs.nFaces) + ") is less than " + std::to_string(faIn) +
        ".");
  }

  if (faIn <= -1) {
    throw std::runtime_error("FSILS: faIn is smaller than zero");
  }

  lhs.face[faIn].nNo = nNo;
  lhs.face[faIn].dof = dof;
  lhs.face[faIn].bGrp = BC_type;
  lhs.face[faIn].glob = linear_solver_node_indices(lhs, gNodes);

  lhs.face[faIn].sharedFlag = face_is_shared.has_value()
                                 ? *face_is_shared
                                 : is_shared_between_processes(lhs, nNo);

  // Store the values and synchronize them on nodes on boundary between
  // processes.
  if (BC_type == BcType::BC_TYPE_Dir) {
    lhs.face[faIn].free_component_mask = Val;

    sum_nodal_values_over_processes(lhs, gNodes, lhs.face[faIn].sharedFlag,
                                    lhs.face[faIn].free_component_mask);
  } else {
    lhs.face[faIn].unit_pressure_load = Val;

    sum_nodal_values_over_processes(lhs, gNodes, lhs.face[faIn].sharedFlag,
                                    lhs.face[faIn].unit_pressure_load);

    lhs.face[faIn].scaled_unit_pressure_load.resize(dof, nNo);

    set_owned_flowrate_derivative(lhs, lhs.face[faIn], lhs.face[faIn].glob,
                                  lhs.face[faIn].unit_pressure_load);
  }
}

} // namespace

void fsils_bc_create(FSILS_lhsType &lhs, int faIn, BcType BC_type,
                     const Vector<int> &gNodes, const Array<double> &Val) {
  create_face(lhs, faIn, BC_type, gNodes, Val, std::nullopt);
}

void fsils_bc_create(FSILS_lhsType &lhs, int faIn, BcType BC_type,
                     const Vector<int> &gNodes, const Array<double> &Val,
                     bool face_is_shared) {
  create_face(lhs, faIn, BC_type, gNodes, Val, face_is_shared);
}

void fsils_bc_create(FSILS_lhsType &lhs, int faIn, int dof, BcType BC_type,
                     const Vector<int> &gNodes) {
  Array<double> Val(dof, gNodes.size());
  fsils_bc_create(lhs, faIn, BC_type, gNodes, Val);
}

/// @brief Frees FSILS boundary condition structure
/// @param lhs 
/// @param faIn 
void fsils_bc_free(FSILS_lhsType& lhs, int faIn)
{
  //IF (.NOT.lhs%face(faIn)%foC) THEN
  //       PRINT *, 'FSILS: Cannot free a face that is not created yet'
  //      STOP "FSILS: FATAL ERROR"
  //END IF

  lhs.face[faIn].foC        = false;
  lhs.face[faIn].nNo        = 0;
  lhs.face[faIn].bGrp       = BcType::BC_TYPE_Dir;
  lhs.face[faIn].res        = 0.0;
  lhs.face[faIn].sharedFlag = false;

  //DEALLOCATE(lhs.face(faIn).glob, lhs.face(faIn).val, lhs.face(faIn).valM)

}

void fsils_bc_update(FSILS_lhsType &lhs, int faIn, const svmp::RankOneTerm &term) {
  auto &face = lhs.face[faIn];
  face.unit_pressure_load = term.left_values;
  set_owned_flowrate_derivative(lhs, face, linear_solver_node_indices(lhs, term.right_nodes),
                                term.right_values);
}
};