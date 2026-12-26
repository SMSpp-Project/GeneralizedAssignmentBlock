/*--------------------------------------------------------------------------*/
/*---------------- File RepairGeneralizedAssignmentSolver.h ----------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class RepairGeneralizedAssignmentSolver, a heuristic
 * Solver for the GeneralizedAssignmentBlock that turns the point the
 * Variable hold (say, the solution of a Lagrangian relaxation, which may
 * violate the assignment constraints) into a feasible assignment, by a
 * greedy construction guided by that point followed by a local search with
 * shift and swap moves and, optionally, with ejection chains and path
 * relinking; it can also improve a given assignment.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __RepairGeneralizedAssignmentSolver
 #define __RepairGeneralizedAssignmentSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "CDASolver.h"

#include "GeneralizedAssignmentBlock.h"

#include <chrono>

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------------- CLASSES ---------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup RepairGeneralizedAssignmentSolver_CLASSES Classes in \
 *            RepairGeneralizedAssignmentSolver.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*----------------- CLASS RepairGeneralizedAssignmentSolver ----------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a repair heuristic for the GeneralizedAssignmentBlock
/** The RepairGeneralizedAssignmentSolver class implements a heuristic
 * Solver for the Generalized Assignment Problem represented by a
 * GeneralizedAssignmentBlock [see GeneralizedAssignmentBlock.h]. It reads
 * the values \f$ \bar{x}_{ij} \in [ 0 , 1 ] \f$ that the Variable of the
 * sub-Block hold, which are typically the solution of the Lagrangian
 * relaxation of the assignment constraints (each job then being assigned to
 * zero, one or more agents) or a convex combination of such solutions, and
 * uses them as the guide of a feasible assignment \f$ \sigma \f$ of the jobs
 * to the agents, built in three phases:
 *
 * - construction: each job j is given the key
 *   \f$ k_{ij} = C_{ij} - \Lambda_j \bar{x}_{ij} \f$ for each agent i it
 *   can go to, with \f$ \Lambda_j \f$ one more than the range of the
 *   \f$ C_{ij} \f$ over these agents, so that a larger \f$ \bar{x}_{ij} \f$
 *   comes before any difference of cost, and the cost decides among the
 *   agents with the same \f$ \bar{x}_{ij} \f$; the jobs are taken in order
 *   of nonincreasing regret, i.e., the difference between their second best
 *   and their best key, and each goes to the agent of smallest key that has
 *   room for it, or, if none has, to the one whose capacity it exceeds
 *   least;
 *
 * - repair: a local search with best improvement over the shift moves (a
 *   job to another agent) and, when none improves, over the swap moves (two
 *   jobs of different agents exchange their agent), where a move improves
 *   if it decreases the total excess
 *   \f$ E( \sigma ) = \sum_i \max\{ 0 , \sum_{ j : \sigma( j ) = i } A_{ij}
 *   - B_i \} \f$, or if it leaves it unchanged and decreases the cost
 *   \f$ \sum_j C_{\sigma( j ) j} \f$; it ends in a feasible assignment
 *   unless it gets stuck in one with \f$ E( \sigma ) > 0 \f$;
 *
 * - improvement: intNRounds rounds of the same local search on the
 *   penalized cost
 *   \f[
 *     P_\alpha( \sigma ) = \sum_j C_{\sigma( j ) j} + \sum_i \alpha_i
 *     \max\{ 0 , \sum_{ j : \sigma( j ) = i } A_{ij} - B_i \} \;\;,
 *   \f]
 *   which lets the search cross the infeasible assignments. The weights
 *   start from \f$ \alpha_i = \sum | C_{ij} | / \sum | A_{ij} | \f$ (the
 *   sums over the pairs not fixed to 1; 1 if either is 0), and after each
 *   round, with \f$ \beta^+ \f$ = dblPenaltyIncr and \f$ \beta^- \f$ =
 *   dblPenaltyDecr,
 *   \f[
 *     \alpha_i \leftarrow \beta^+ \alpha_i \;\; \mbox{for each } i
 *     \mbox{ over its capacity, if } \sigma \mbox{ is infeasible}
 *     \;\;,\qquad
 *     \alpha_i \leftarrow \beta^- \alpha_i \;\; \mbox{for all } i
 *     \mbox{, if } \sigma \mbox{ is feasible} \;\;,
 *   \f]
 *   so that the search is pushed back toward the feasible region when it
 *   leaves it and allowed to leave it again when it is there; these are
 *   the adaptive weights of
 *
 *     M. Yagiura, T. Ibaraki, F. Glover "An ejection chain approach for the
 *     generalized assignment problem" INFORMS Journal on Computing 16(2),
 *     133-151, 2004
 *
 *   here updated by two constant factors;
 *
 * - ejection chains: if intChainLength > 0, intChainRounds rounds of a
 *   local search on the same penalized cost, with the same weights, from
 *   the best feasible assignment found so far (or from the current one if
 *   there is none), over the ejection chains of Yagiura et al.: job
 *   \f$ j_1 \f$ leaves its agent \f$ i_1 \f$ for the agent \f$ i_2 \f$ of
 *   job \f$ j_2 \f$, which leaves for the agent \f$ i_3 \f$ of job
 *   \f$ j_3 \f$, and so on, the agents being all different, and the last
 *   job \f$ j_k \f$ goes either to \f$ i_1 \f$ (a cycle, a swap if k = 2)
 *   or to an agent out of the chain (a path, a shift if k = 1), for k up to
 *   intChainLength. A job only goes to the agents of its candidate list,
 *   the intCandAgents ones of smallest reduced cost
 *   \f$ r_{ij} = L_{ij} + v_i A_{ij} \f$, where \f$ L_{ij} \f$ is the
 *   cost of item j in the Objective of sub-Block i (its profit, where a
 *   LagrangianDualSolver writes the Lagrangian cost
 *   \f$ C_{ij} - u_j \f$) and \f$ v_i \geq 0 \f$ prices the capacity
 *   of agent i: if some \f$ L_{ij} \f$ differs from \f$ C_{ij} \f$,
 *   \f$ v_i \f$ is the dual of the capacity in the continuous relaxation
 *   of the knapsack of agent i with costs \f$ L_{ij} \f$; otherwise
 *   \f$ L_{ij} = C_{ij} \f$ and \f$ v \f$ is the best point of
 *   intLagIter iterations of a subgradient method on the Lagrangian
 *   relaxation of the capacity constraints,
 *   \f$ \max_{ v \geq 0 } \, \phi( v ) = \sum_j \min_i \{ C_{ij} +
 *   v_i A_{ij} \} - \sum_i v_i B_i \f$, with the step of Polyak
 *   \f$ v \leftarrow \max\{ 0 , v + \theta ( \bar{z} - \phi( v ) ) g /
 *   \| g \|^2 \} \f$, \f$ g \f$ the subgradient (its norm over the
 *   components with \f$ v_i > 0 \f$ or \f$ g_i > 0 \f$), \f$ \bar{z} \f$ the
 *   cost of the best assignment found (or \f$ \sum_j \max_i | C_{ij} | \f$
 *   if none), and \f$ \theta = 2 \f$ halved after 10 iterations without
 *   improvement [B. T. Polyak, "Minimization of unsmooth functionals", USSR
 *   Computational Mathematics and Mathematical Physics 9(3), 14-29, 1969].
 *   The starting jobs \f$ j_1 \f$ are scanned
 *   cyclically and the best chain of the first one that has an improving
 *   chain is taken (first improvement over \f$ j_1 \f$, best improvement
 *   over its chains); \f$ i_2 \f$ ranges over the candidate list of
 *   \f$ j_1 \f$, and each further step is greedy, taking the agent t out
 *   of the chain in the candidate list of the job in hand and the job of t
 *   that minimize the change of the penalized cost so far plus the least
 *   change of cost of that job to another agent of its list. With K =
 *   intCandAgents, \f$ \ell \f$ = intChainLength and \f$ \bar{n} \f$
 *   the average number of jobs of an agent, the chains of one starting job
 *   cost \f$ O( K^2 \ell \bar{n} ) \f$, each step and each end of a chain
 *   being evaluated in O(1) out of the loads of the agents; the weights are
 *   updated after each round as above;
 *
 * - path relinking: if intPathRelink > 0 and intElite > 0, the feasible
 *   assignments met along the way (each new best one, and each round of
 *   the ejection chains that ends in a feasible one) make a pool of the
 *   intElite best distinct ones, and intPathRelink times an assignment of
 *   the pool, taken in turn among those that differ from the best one in
 *   two jobs at least, walks toward the best one, each step moving to its
 *   agent in the best one the job whose move changes the penalized cost
 *   least; the point of the walk (the two ends excluded) of least penalized
 *   cost is the start of intChainRounds more rounds of the ejection chains,
 *   as in
 *
 *     M. Yagiura, T. Ibaraki, F. Glover "A path relinking approach with
 *     ejection chains for the generalized assignment problem" European
 *     Journal of Operational Research 169(2), 548-569, 2006
 *
 *   the walk costing \f$ O( d^2 ) \f$ with d the number of jobs where the
 *   two assignments differ.
 *
 * With intKeepElite = 1 the pool survives from a compute() to the next, so
 * that a Solver called again (say, from the incumbent of a branch-and-bound
 * each time it improves) relinks toward the assignments of the earlier
 * calls; those that do not respect the fixings of the new call are dropped.
 *
 * With intStart = 1 the Solver improves a given assignment rather than
 * building one: the start is the one given by set_start(), if any, or else
 * the one the Variable hold, if they hold one (each job with exactly one
 * \f$ \bar{x}_{ij} \geq 1/2 \f$); the jobs that the fixings send
 * elsewhere are placed by the construction above, which also places them
 * all when there is no start. If the assignment so obtained is feasible
 * and intChainLength > 0, the repair and the rounds with the shift and the
 * swap moves, whose swaps cost \f$ O( N^2 ) \f$ each, are skipped and the
 * ejection chains start from it at once; a feasible start that respects the
 * fixings is never worsened, being the first solution recorded.
 *
 * With intPrices = 1 the reduced costs of the candidate lists are
 * \f$ r_{ij} = C_{ij} + y_j + v_i A_{ij} \f$, where \f$ y_j \f$ is the
 * dual value of the j-th Constraint of the group "assign" of the
 * GeneralizedAssignmentBlock, i.e., the multiplier of the Lagrangian term
 * \f$ y_j ( \sum_i x_{ij} - 1 ) \f$ that LagrangianDualSolver::
 * get_dual_solution() writes there, and \f$ v_i \f$ is the dual of the
 * continuous knapsack as above; this whenever some \f$ y_j \f$ is nonzero,
 * the reduced costs being otherwise those above.
 *
 * The best feasible assignment met along the way, after any move, is the
 * solution. The Variable that are fixed (in the sub-Block, or as
 * ColVariable) are respected: a job whose Variable of agent i is fixed to 1
 * stays with agent i, and a job never goes to an agent whose Variable is
 * fixed to 0; if the fixings themselves cannot be part of a feasible
 * assignment (a job fixed to two agents or to none, or agents whose fixed
 * jobs exceed their capacity) compute() returns kInfeasible.
 *
 * The costs are those of the GeneralizedAssignmentBlock, which only its
 * chg_costs() changes, while the Objective of the sub-Block may hold
 * different ones (a LagrangianDualSolver writes there the Lagrangian
 * costs); they are read at each compute(), and the assignments kept by
 * intKeepElite are priced again with them; the resources and the
 * capacities are those of the sub-Block, which hold the capacity
 * Constraint. compute() does not write into the Variable, which still hold
 * the guide afterwards; get_var_solution() writes the solution there.
 *
 * Being a heuristic, the Solver never proves optimality: when a feasible
 * assignment is found compute() returns kLowPrecision, or kStopIter /
 * kStopTime if intMaxIter moves or dblMaxTime seconds have been spent;
 * when none is found it returns kStopIter / kStopTime in the same cases,
 * and kError otherwise. get_ub() and get_var_value() are the cost of the
 * solution, get_lb() is - Inf. */

class RepairGeneralizedAssignmentSolver : public CDASolver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Types
 *  @{ */

 using Index = Block::Index;

/*--------------------------------------------------------------------------*/
 /// public enum for the int algorithmic parameters
 /** Public enum describing the int algorithmic parameters that
  * RepairGeneralizedAssignmentSolver has in addition to those of Solver;
  * the value intLastRGASlvPar is provided so that the list can be extended
  * by derived classes. */

 enum int_par_type_RGASlv {
  intNRounds = intLastAlgPar ,  ///< rounds of the penalized local search
  intChainLength ,  ///< the most jobs an ejection chain moves
  intChainRounds ,  ///< rounds of the search over the ejection chains
  intCandAgents ,   ///< the agents in the candidate list of a job
  intLagIter ,      ///< subgradient iterations for the capacity prices
  intStart ,        ///< 1 = improve a given assignment
  intPrices ,       ///< 1 = the duals of "assign" price the candidates
  intPathRelink ,   ///< iterations of the path relinking
  intElite ,        ///< the assignments in the pool of the path relinking
  intKeepElite ,    ///< 1 = the pool is kept from a compute() to the next
  intLastRGASlvPar  ///< first allowed new int parameter for derived classes
  };

/*--------------------------------------------------------------------------*/
 /// public enum for the double algorithmic parameters
 /** Public enum describing the double algorithmic parameters that
  * RepairGeneralizedAssignmentSolver has in addition to those of Solver;
  * the value dblLastRGASlvPar is provided so that the list can be extended
  * by derived classes. */

 enum dbl_par_type_RGASlv {
  dblPenaltyIncr = dblLastAlgPar ,  ///< increase of an excess weight
  dblPenaltyDecr ,                  ///< decrease of the excess weights
  dblLastRGASlvPar  ///< first allowed new dbl parameter for derived classes
  };

/** @} ---------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

 /// constructor: no Block, default parameters
 RepairGeneralizedAssignmentSolver( void ) : CDASolver() {}

/*--------------------------------------------------------------------------*/
 /// destructor
 ~RepairGeneralizedAssignmentSolver() override = default;

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the (pointer to the) Block, which must be a GeneralizedAssignmentBlock
 void set_Block( Block * block ) override;

/*--------------------------------------------------------------------------*/

 using CDASolver::set_par;  // keep the other set_par() visible
 using CDASolver::get_int_par;
 using CDASolver::get_dbl_par;

 /// set the int parameters of RepairGeneralizedAssignmentSolver
 /** Set the int parameters of RepairGeneralizedAssignmentSolver:
  *
  * - intMaxIter [Inf]: the maximum number of moves of the local search in
  *   each compute(), the repair and the rounds together;
  *
  * - intLogVerb [0]: with a positive value and a log stream, compute()
  *   writes there the cost of the solution and the number of moves;
  *
  * - intNRounds [10]: the number of rounds of the local search on the
  *   penalized cost after the repair, 0 meaning that the solution is the
  *   one of the repair;
  *
  * - intChainLength [0]: the largest number of jobs that an ejection chain
  *   moves, 0 meaning that there is no search over the ejection chains
  *   (1 gives the shifts, 2 also the swaps and the paths of two jobs);
  *
  * - intChainRounds [100]: the number of rounds of the search over the
  *   ejection chains;
  *
  * - intCandAgents [10]: the number of agents in the candidate list of a
  *   job, those of smallest reduced cost, 0 meaning all the agents;
  *
  * - intLagIter [100]: the number of iterations of the subgradient method
  *   that prices the capacities when the sub-Block hold no Lagrangian
  *   costs [see the general notes of the class], 0 meaning \f$ v = 0 \f$;
  *
  * - intStart [0]: 0 builds the assignment by the construction, 1 starts
  *   from the one given by set_start() or held by the Variable, if any
  *   [see the general notes of the class];
  *
  * - intPrices [0]: 1 takes the duals of the Constraint "assign" as the
  *   multipliers of the reduced costs, when some is nonzero;
  *
  * - intPathRelink [0]: the number of iterations of the path relinking
  *   after the ejection chains, 0 meaning none;
  *
  * - intElite [10]: the number of assignments in the pool of the path
  *   relinking;
  *
  * - intKeepElite [0]: 1 keeps the pool of the path relinking from a
  *   compute() to the next, as long as the Block, its size and intElite do
  *   not change, the assignments that do not respect the fixings of the new
  *   call being dropped at its start; 0 starts each call with an empty
  *   pool. */

 void set_par( idx_type par , int value ) override;

/*--------------------------------------------------------------------------*/
 /// set the double parameters of RepairGeneralizedAssignmentSolver
 /** Set the double parameters of RepairGeneralizedAssignmentSolver:
  *
  * - dblMaxTime [Inf]: the maximum time, in seconds, of each compute();
  *
  * - dblPenaltyIncr [1.3]: \f$ \beta^+ \f$, after a round ending in an
  *   infeasible assignment the factor of the weight of each agent over its
  *   capacity [see the general notes of the class];
  *
  * - dblPenaltyDecr [0.8]: \f$ \beta^- \f$, after a round ending in a
  *   feasible assignment the factor of the weight of every agent. */

 void set_par( idx_type par , double value ) override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastRGASlvPar ) );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastRGASlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  switch( par ) {
   case( intNRounds ):     return( 10 );
   case( intChainLength ): return( 0 );
   case( intChainRounds ): return( 100 );
   case( intCandAgents ):  return( 10 );
   case( intLagIter ):     return( 100 );
   case( intStart ):       return( 0 );
   case( intPrices ):      return( 0 );
   case( intPathRelink ):  return( 0 );
   case( intElite ):       return( 10 );
   case( intKeepElite ):   return( 0 );
   default:                return( CDASolver::get_dflt_int_par( par ) );
   }
  }

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( par == dblPenaltyIncr )
   return( 1.3 );
  if( par == dblPenaltyDecr )
   return( 0.8 );
  return( CDASolver::get_dflt_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intNRounds" )
   return( intNRounds );
  if( name == "intChainLength" )
   return( intChainLength );
  if( name == "intChainRounds" )
   return( intChainRounds );
  if( name == "intCandAgents" )
   return( intCandAgents );
  if( name == "intLagIter" )
   return( intLagIter );
  if( name == "intStart" )
   return( intStart );
  if( name == "intPrices" )
   return( intPrices );
  if( name == "intPathRelink" )
   return( intPathRelink );
  if( name == "intElite" )
   return( intElite );
  if( name == "intKeepElite" )
   return( intKeepElite );
  return( CDASolver::int_par_str2idx( name ) );
  }

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblPenaltyIncr" )
   return( dblPenaltyIncr );
  if( name == "dblPenaltyDecr" )
   return( dblPenaltyDecr );
  return( CDASolver::dbl_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string _nr = "intNRounds";
  static const std::string _cl = "intChainLength";
  static const std::string _cr = "intChainRounds";
  static const std::string _ca = "intCandAgents";
  static const std::string _li = "intLagIter";
  static const std::string _st = "intStart";
  static const std::string _pr = "intPrices";
  static const std::string _pl = "intPathRelink";
  static const std::string _el = "intElite";
  static const std::string _ke = "intKeepElite";
  switch( idx ) {
   case( intNRounds ):     return( _nr );
   case( intChainLength ): return( _cl );
   case( intChainRounds ): return( _cr );
   case( intCandAgents ):  return( _ca );
   case( intLagIter ):     return( _li );
   case( intStart ):       return( _st );
   case( intPrices ):      return( _pr );
   case( intPathRelink ):  return( _pl );
   case( intElite ):       return( _el );
   case( intKeepElite ):   return( _ke );
   default:                return( CDASolver::int_par_idx2str( idx ) );
   }
  }

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string _pi = "dblPenaltyIncr";
  static const std::string _pd = "dblPenaltyDecr";
  if( idx == dblPenaltyIncr )
   return( _pi );
  if( idx == dblPenaltyDecr )
   return( _pd );
  return( CDASolver::dbl_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
 /// sets the assignment that compute() starts from when intStart = 1
 /** Sets the assignment that compute() starts from when intStart = 1, job j
  * going to agent \p asg[ j ]; it stays until it is set again, and it is
  * ignored, the Variable being read instead, if it is empty or if it has
  * not one entry for each job. An entry that is not an agent leaves its job
  * to the construction. */

 void set_start( std::vector< Index > asg ) { v_given = std::move( asg ); }

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the GeneralizedAssignmentBlock
 *  @{ */

 /// looks for a feasible assignment guided by the point of the Variable
 /** Runs the construction, the repair and the improvement described in the
  * general notes of the class, then the search over the ejection chains if
  * intChainLength > 0 and the path relinking if intPathRelink > 0, out of
  * the current values and fixings of the Variable (or out of the start,
  * with intStart = 1), and returns what is said there. \p changedvars is
  * ignored, the data being read again at each call. The
  * GeneralizedAssignmentBlock is read_lock()-ed for the whole call, unless
  * the identity of the Solver owns it already [see Block::is_owned_by()]:
  * kBlockLocked is returned if it cannot be. */

 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any)
 *  @{ */

 /// no lower bound is known: - Inf
 [[nodiscard]] OFValue get_lb( void ) override {
  return( - Inf< OFValue >() );
  }

/*--------------------------------------------------------------------------*/
 /// the cost of the solution, + Inf if there is none
 [[nodiscard]] OFValue get_ub( void ) override { return( f_value ); }

/*--------------------------------------------------------------------------*/
 /// the cost of the solution, + Inf if there is none
 [[nodiscard]] OFValue get_var_value( void ) override { return( f_value ); }

/*--------------------------------------------------------------------------*/
 /// whether the last compute() has found a feasible assignment
 [[nodiscard]] bool has_var_solution( void ) override {
  return( f_has_sol );
  }

/*--------------------------------------------------------------------------*/
 /// whether the last compute() has found a feasible assignment
 [[nodiscard]] bool is_var_feasible( void ) override {
  return( f_has_sol );
  }

/*--------------------------------------------------------------------------*/
 /// writes the solution into the Variable of the sub-Block
 /** Writes the solution into the Variable of the sub-Block, x_{ij} = 1 if
  * job j is assigned to agent i and 0 otherwise; it is an error to call it
  * if has_var_solution() is false. */

 void get_var_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// there is no dual solution
 [[nodiscard]] bool has_dual_solution( void ) override { return( false ); }

/*--------------------------------------------------------------------------*/
 /// there is no dual solution: nothing is done
 void get_dual_solution( Configuration * solc = nullptr ) override {}

/*--------------------------------------------------------------------------*/
 /// the number of moves of the last compute()
 [[nodiscard]] long get_elapsed_iterations( void ) const override {
  return( f_moves );
  }

/*--------------------------------------------------------------------------*/
 /// the time of the last compute(), in seconds
 [[nodiscard]] double get_elapsed_time( void ) const override {
  return( f_time );
  }

/** @} ---------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/
/** @name Changing the data of the model
 *  @{ */

 /// the Modification are not needed: compute() reads the data each time
 void add_Modification( sp_Mod & mod ) override {}

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// reads the data, the guide and the fixings; false if these are infeasible
 bool read_instance( void );

/*--------------------------------------------------------------------------*/
 /// places the jobs of the start that the fixings allow; false if none
 bool place_start( void );

/*--------------------------------------------------------------------------*/
 /// the greedy construction, placing the jobs not placed yet
 void construct( void );

/*--------------------------------------------------------------------------*/
 /// the local search, lexicographic if \p alpha is empty, penalized if not
 /** Moves the current assignment by the best improving shift move, or the
  * best improving swap move if no shift move improves, until none improves
  * or a limit is hit; with \p alpha empty a move improves if it decreases
  * the total excess, or it leaves it unchanged and decreases the cost, with
  * \p alpha nonempty if it decreases the cost plus the excess of each agent
  * i weighted by alpha[ i ]. Returns false if a limit has been hit. */

 bool local_search( const std::vector< double > & alpha );

/*--------------------------------------------------------------------------*/
 /// updates the weights of the penalized cost after a round
 void update_weights( std::vector< double > & alpha );

/*--------------------------------------------------------------------------*/
 /// the rounds of the search over the ejection chains
 /** Runs the intChainRounds rounds of the search over the ejection chains
  * described in the general notes of the class, with the weights \p alpha,
  * which it updates after each round. */

 void chain_phase( std::vector< double > & alpha );

/*--------------------------------------------------------------------------*/
 /// intChainRounds rounds of the ejection chains from the current assignment
 /** Returns false if a limit has been hit. */

 bool chain_rounds( std::vector< double > & alpha );

/*--------------------------------------------------------------------------*/
 /// the path relinking described in the general notes of the class
 /** Returns false if a limit has been hit. */

 bool path_relink( std::vector< double > & alpha );

/*--------------------------------------------------------------------------*/
 /// offers the current assignment, worth \p cost, to the pool
 void offer( double cost );

/*--------------------------------------------------------------------------*/
 /// drops from the pool the assignments that violate the current fixings
 void filter_elite( void );

/*--------------------------------------------------------------------------*/
 /// the reduced costs, the candidate lists and the job lists of the agents
 void chain_prepare( void );

/*--------------------------------------------------------------------------*/
 /// the search over the ejection chains on the penalized cost
 /** Moves the current assignment by the best ejection chain of the first
  * starting job that has an improving one, until none improves the cost
  * plus the excess of each agent i weighted by alpha[ i ], or a limit is
  * hit. Returns false if a limit has been hit. */

 bool chain_search( const std::vector< double > & alpha );

/*--------------------------------------------------------------------------*/
 /// moves job j to agent h, keeping the loads, the cost and the job lists
 void chain_move( Index j , Index h );

/*--------------------------------------------------------------------------*/
 /// records the current assignment if it is feasible and better than the best
 void record( void );

/*--------------------------------------------------------------------------*/
 /// the excess of agent i if its load were \p load
 [[nodiscard]] double excess( Index i , double load ) const {
  return( load > v_B[ i ] + v_tol[ i ] ? load - v_B[ i ] : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// whether job j may go to agent i
 [[nodiscard]] bool allowed( Index i , Index j ) const {
  return( v_fix[ i * f_N + j ] != 1 );
  }

/*--------------------------------------------------------------------------*/
 /// whether the load of every agent is within its capacity
 [[nodiscard]] bool feasible( void ) const {
  for( Index i = 0 ; i < f_M ; ++i )
   if( v_load[ i ] > v_B[ i ] + v_tol[ i ] )
    return( false );
  return( true );
  }

/*--------------------------------------------------------------------------*/
 /// whether a limit (moves or time) has been hit
 bool out_of_limits( void );

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS ----------------------------*/
/*--------------------------------------------------------------------------*/

 GeneralizedAssignmentBlock * f_GAB = nullptr;  ///< the Block, as what it is

 int f_max_iter = Inf< int >();  ///< intMaxIter
 int f_log_verb = 0;             ///< intLogVerb
 int f_n_rounds = 10;            ///< intNRounds
 int f_chain_len = 0;            ///< intChainLength
 int f_chain_rounds = 100;       ///< intChainRounds
 int f_cand_agents = 10;         ///< intCandAgents
 int f_lag_iter = 100;           ///< intLagIter
 int f_start_mode = 0;           ///< intStart
 int f_prices = 0;               ///< intPrices
 int f_pr_iter = 0;              ///< intPathRelink
 int f_elite = 10;               ///< intElite
 int f_keep_elite = 0;           ///< intKeepElite
 double f_max_time = Inf< double >();  ///< dblMaxTime
 double f_pen_incr = 1.3;        ///< dblPenaltyIncr
 double f_pen_decr = 0.8;        ///< dblPenaltyDecr

 Index f_M = 0;                  ///< the number of agents
 Index f_N = 0;                  ///< the number of jobs
 std::vector< double > v_C;      ///< the costs, agent-wise
 std::vector< double > v_A;      ///< the resources used, agent-wise
 std::vector< double > v_B;      ///< the capacities
 std::vector< double > v_tol;    ///< the tolerance on each capacity
 std::vector< double > v_guide;  ///< the guide, agent-wise
 std::vector< unsigned char > v_fix;
 ///< agent-wise: 0 = free, 1 = fixed to 0, 2 = fixed to 1
 std::vector< char > v_forced;   ///< 1 if job j is fixed to its agent

 std::vector< Index > v_asg;     ///< the current assignment
 std::vector< double > v_load;   ///< the current load of each agent
 double f_cost = 0;              ///< the cost of the current assignment

 std::vector< double > v_rc;     ///< the reduced costs, agent-wise
 Index f_K = 0;                  ///< the length of the candidate lists
 std::vector< Index > v_cand;    ///< the candidate lists, job-wise
 std::vector< Index > v_ncand;   ///< the length of each candidate list
 std::vector< Index > v_cheap;   ///< the cheapest agent in each list
 std::vector< double > v_cheap1; ///< its cost
 std::vector< double > v_cheap2; ///< the second least cost in the list
 std::vector< Index > v_ajobs;   ///< the jobs of each agent, agent-wise
 std::vector< Index > v_acnt;    ///< the number of jobs of each agent
 std::vector< Index > v_apos;    ///< the place of each job in its list
 std::vector< char > v_inchain;  ///< 1 if the agent is in the chain
 std::vector< Index > v_pj;      ///< the jobs of the chain at hand
 std::vector< Index > v_pa;      ///< their agents
 std::vector< Index > v_bj;      ///< the jobs of the best chain
 std::vector< Index > v_ba;      ///< their agents
 Index f_next = 0;               ///< the next starting job of the chains

 std::vector< Index > v_given;   ///< the start given by set_start()
 std::vector< Index > v_start;   ///< the start read from the Variable
 std::vector< Index > v_elite;   ///< the pool, assignment-wise
 std::vector< double > v_eval;   ///< the cost of each one in the pool
 Index f_nelite = 0;             ///< the assignments in the pool
 Index f_pr_next = 0;            ///< the next one to relink
 std::vector< Index > v_diff;    ///< the jobs of a walk, in its order

 std::vector< Index > v_sol;     ///< the best feasible assignment
 double f_value = Inf< double >();  ///< its cost, + Inf if there is none
 bool f_has_sol = false;         ///< whether there is one

 long f_moves = 0;               ///< the moves of the last compute()
 double f_time = 0;              ///< the time of the last compute()
 bool f_stop_iter = false;       ///< intMaxIter has stopped compute()
 bool f_stop_time = false;       ///< dblMaxTime has stopped compute()
 std::chrono::steady_clock::time_point f_start;  ///< start of compute()

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;  // insert it in the Solver factory

/*--------------------------------------------------------------------------*/

 };  // end( class( RepairGeneralizedAssignmentSolver ) )

/** @} end( group( RepairGeneralizedAssignmentSolver_CLASSES ) ) */

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

#endif  /* RepairGeneralizedAssignmentSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------- End File RepairGeneralizedAssignmentSolver.h --------------*/
/*--------------------------------------------------------------------------*/
