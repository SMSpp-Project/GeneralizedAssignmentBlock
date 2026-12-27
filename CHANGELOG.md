# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `is_feasible()` checks the assignment constraints, out of the values of
  the Variable or of the abstract representation, with the tolerance of
  the `BinaryKnapsackBlock` (the base class only checked the sub-Block), so
  that the incumbent of a reoptimizing branch-and-bound is checked after a
  change of the problem; the unit test checks it on an assignment and on
  two that are not

- initial module skeleton generated from ModuleTemplate

- `GeneralizedAssignmentBlock`, the Generalized Assignment Problem as one
  minimization `BinaryKnapsackBlock` for each agent, linked by the
  assignment constraints, with the instances of types A, B, C and D of the
  OR-Library and of types D and E of Yagiura in the GitLab Package Registry,
  which CMake downloads into `data/txt` when the tests need them

- `get_R3_Block()` gives an identical copy of the
  `GeneralizedAssignmentBlock`, whose sub-Block are the copies of its own,
  and `map_back_solution()` / `map_forward_solution()` write the solution of
  one into the other

- `RepairGeneralizedAssignmentSolver`, a heuristic that turns the point the
  Variable hold (say, the solution of the Lagrangian relaxation) into a
  feasible assignment by a greedy construction guided by it and a local
  search with shift and swap moves on the excess and on the penalized cost,
  respecting the fixed Variable, which can be the primal recovery of a
  `PrimalProximalHeur`

- `RepairGeneralizedAssignmentSolver` can go on with a local search over the
  ejection chains of Yagiura, Ibaraki and Glover on the penalized cost, the
  agents of each job restricted to those of smallest reduced cost, the
  Lagrangian costs that the sub-Block hold plus a price of the capacities;
  `intChainLength` (default 0, no ejection chains), `intChainRounds`,
  `intCandAgents` and `intLagIter` set it

- `RepairGeneralizedAssignmentSolver` can improve a given assignment, the
  one `set_start()` gives or the one the Variable hold, the ejection chains
  starting at once from it when it is feasible (`intStart`, default 0, the
  construction as before); it can price the candidate lists by the duals of
  the assignment constraints, which `LagrangianDualSolver` writes there
  (`intPrices`, default 0), and go on with the path relinking of Yagiura,
  Ibaraki and Glover between the best assignment and a pool of good ones
  (`intPathRelink`, default 0, none, and `intElite`, default 10)

- `intKeepElite` of `RepairGeneralizedAssignmentSolver` (default 0) keeps
  the pool of the path relinking from a `compute()` to the next, the
  assignments that do not respect the fixings of the new call being
  dropped, so that a Solver called again from an improved start (say, by
  `strImproveBSC` of `PrimalProximalHeur`) relinks toward the assignments
  of the earlier calls

### Changed

- the physical Modification of `chg_capacity()` say whether the region of
  the agent shrinks or grows, and those of `chg_costs()` whether the
  objective goes up or down when all the costs move the same way, as those
  of the `BinaryKnapsackBlock` that issues them do, so that a
  reoptimizing branch-and-bound keeps the bounds that stay valid

- the Doxygen of `RepairGeneralizedAssignmentSolver` writes in LaTeX the
  penalized cost, the starting weights and their update by
  `dblPenaltyIncr` and `dblPenaltyDecr`, and the subgradient method of
  `intLagIter`, with the step of Polyak, its constant and the bound it
  uses

- the makefiles of a new module give its shared library by default on Linux
  and on macOS, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

### Fixed

- `GeneralizedAssignmentBlock::chg_costs()` and `chg_capacity()` change the
  costs and the capacity of an agent, in the `BinaryKnapsackBlock` of the
  agent too: the costs could only be changed as the profits of the
  sub-Block, which left `get_Costs()` and the copies of `get_R3_Block()` with
  the costs loaded, so that `RepairGeneralizedAssignmentSolver` priced its
  assignments with them and a `BranchAndXSolver` using it gave the value of
  the old costs as optimal. The pool that `RepairGeneralizedAssignmentSolver`
  keeps with `intKeepElite` is priced again at each `compute()`. The unit
  test checks a change of the costs

- `RepairGeneralizedAssignmentSolver::compute()` holds the mutex of the
  `Solver` by a `std::unique_lock` and `read_lock()`s the
  `GeneralizedAssignmentBlock` for the whole call by a `BlockLock`, unless
  its identity owns it already (as lent to it), as `Block.h` asks of a
  `Solver` that reads its `Block`: a write lock of another thread makes it
  wait, one of another owner in its thread makes it return `kBlockLocked`,
  and an exception gives both locks back

- `RepairGeneralizedAssignmentSolver` keeps in view the `get_*_par()` by
  name, which those by index it redefines hid when it is the static type of
  the call; `GeneralizedAssignmentBlock` keeps in view
  `Block::load( const std::string & , char )`, which its `load()` from
  memory hid
