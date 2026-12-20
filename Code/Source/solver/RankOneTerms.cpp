// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "RankOneTerms.h"

#include "Core/Exception.h"

namespace svmp {
namespace {

void validate_factor(const Vector<int>& nodes, const Array<double>& values,
                     const Vector<int>& mesh_to_solver)
{
  check<CoreException>(nodes.size() == values.ncols(),
      "A rank-one factor requires one column per node", StatusCode::InvalidArgument);

  for (int a = 0; a < nodes.size(); ++a) {
    const int node = nodes(a);
    if (node < 0 || node >= mesh_to_solver.size()) {
      check_index(node, mesh_to_solver.size());
    }
    const int mapped = mesh_to_solver(node);
    if (mapped < 0 || mapped >= mesh_to_solver.size()) {
      check_index(mapped, mesh_to_solver.size());
    }
  }
}

} // namespace

void RankOneTerms::add(const RankOneTerm& term, const Vector<int>& mesh_to_solver, int owned_nodes)
{
  check<CoreException>(owned_nodes >= 0 && owned_nodes <= mesh_to_solver.size(),
      "Owned node count is outside the local node range", StatusCode::InvalidArgument);
  const int components = term.left_values.nrows();
  check<CoreException>(components > 0 && components == term.right_values.nrows(),
      "Rank-one factors must have the same positive component count", StatusCode::InvalidArgument);
  validate_factor(term.left_nodes, term.left_values, mesh_to_solver);
  validate_factor(term.right_nodes, term.right_values, mesh_to_solver);

  // Count owned columns to allocate exactly the storage needed for the right factor.
  int right_size = 0;
  for (int a = 0; a < term.right_nodes.size(); ++a) {
    if (mesh_to_solver(term.right_nodes(a)) < owned_nodes) {
      ++right_size;
    }
  }

  auto& stored = terms.emplace_back();
  try {
    stored.coefficient = term.coefficient;
    stored.left_nodes.resize(term.left_nodes.size());
    stored.left_values = term.left_values;
    for (int a = 0; a < term.left_nodes.size(); ++a) {
      stored.left_nodes(a) = mesh_to_solver(term.left_nodes(a));
    }

    stored.right_nodes.resize(right_size);
    stored.right_values.resize(components, right_size);
    int column = 0;
    for (int a = 0; a < term.right_nodes.size(); ++a) {
      const int node = mesh_to_solver(term.right_nodes(a));
      if (node >= owned_nodes) {
        continue;
      }
      stored.right_nodes(column) = node;
      for (int i = 0; i < components; ++i) {
        stored.right_values(i, column) = term.right_values(i, a);
      }
      ++column;
    }
  } catch (...) {
    terms.pop_back();
    throw;
  }
}

} // namespace svmp
