// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_RANK_ONE_TERMS_H
#define SVMP_RANK_ONE_TERMS_H

#include "Array.h"
#include "Vector.h"

#include <cstddef>
#include <vector>

namespace svmp {

/// @brief An unscaled contribution \f$c L R^\top\f$ to the linear operator.
///
/// Each factor has its own node list and one column of values per listed
/// node, in list order. Repeated entries for a node contribute additively.
/// Both arrays have the same positive number of component rows, including
/// when either local support is empty and its array has zero columns.
struct RankOneTerm {
  /// @brief Signed multiplier \f$c\f$.
  double coefficient = 0.0;
  /// @brief Output nodes of \f$L\f$.
  Vector<int> left_nodes;
  Array<double> left_values;
  /// @brief Input nodes of \f$R\f$.
  Vector<int> right_nodes;
  Array<double> right_values;
};

/// @brief Rank-one terms for one assembly, stored in local solver numbering.
class RankOneTerms {
public:
  /// @brief Copy a term from local mesh numbering into solver numbering.
  ///
  /// All ranks must submit the same logical terms in the same order, even
  /// with empty local supports. This method performs no MPI communication.
  ///
  /// All local left entries are needed to update each copy of the output.
  /// Only owned right entries are stored so the global dot product counts
  /// each shared node once.
  ///
  /// Neither term nor mesh_to_solver may reference stored data.
  /// @param term Assembled nodal values, already summed at shared nodes.
  /// @param mesh_to_solver Maps local mesh indices to local solver indices.
  /// @param owned_nodes Solver indices in [0, owned_nodes) belong to this rank.
  void add(const RankOneTerm& term, const Vector<int>& mesh_to_solver, int owned_nodes);

  /// @brief Discard the current assembly's terms while retaining vector capacity.
  void clear() { terms.clear(); }
  bool empty() const { return terms.empty(); }
  std::size_t size() const { return terms.size(); }
  auto begin() const { return terms.begin(); }
  auto end() const { return terms.end(); }

private:
  std::vector<RankOneTerm> terms;
};

} // namespace svmp

#endif
