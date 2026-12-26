/*--------------------------------------------------------------------------*/
/*--------------- File RepairGeneralizedAssignmentSolver.cpp ---------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the RepairGeneralizedAssignmentSolver class.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- IMPLEMENTATION -----------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "RepairGeneralizedAssignmentSolver.h"

#include <algorithm>

#include <numeric>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register RepairGeneralizedAssignmentSolver in the Solver factory

SMSpp_insert_in_factory_cpp_0( RepairGeneralizedAssignmentSolver );

/*--------------------------------------------------------------------------*/
/*------------------------------- CONSTANTS --------------------------------*/
/*--------------------------------------------------------------------------*/

// what a move has to improve by to be taken, and the relative tolerance on
// the capacities
static constexpr double kEps = 1e-9;

/*--------------------------------------------------------------------------*/
/*-------------- METHODS OF RepairGeneralizedAssignmentSolver --------------*/
/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 GeneralizedAssignmentBlock * gab = nullptr;
 if( block ) {
  gab = dynamic_cast< GeneralizedAssignmentBlock * >( block );
  if( ! gab )
   throw( std::invalid_argument( "RepairGeneralizedAssignmentSolver::"
				 "set_Block: the Block is not a "
				 "GeneralizedAssignmentBlock" ) );
  }

 CDASolver::set_Block( block );
 f_GAB = gab;
 f_nelite = 0;  // the pool is of the old Block
 f_has_sol = false;
 f_value = Inf< double >();
 v_sol.clear();

 }  // end( RepairGeneralizedAssignmentSolver::set_Block )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ): f_max_iter = value; break;
  case( intLogVerb ): f_log_verb = value; break;
  case( intNRounds ): f_n_rounds = std::max( value , 0 ); break;
  case( intChainLength ): f_chain_len = std::max( value , 0 ); break;
  case( intChainRounds ): f_chain_rounds = std::max( value , 0 ); break;
  case( intCandAgents ):  f_cand_agents = std::max( value , 0 ); break;
  case( intLagIter ):     f_lag_iter = std::max( value , 0 ); break;
  case( intStart ):       f_start_mode = std::max( value , 0 ); break;
  case( intPrices ):      f_prices = std::max( value , 0 ); break;
  case( intPathRelink ):  f_pr_iter = std::max( value , 0 ); break;
  case( intElite ):       f_elite = std::max( value , 0 ); break;
  case( intKeepElite ):   f_keep_elite = std::max( value , 0 ); break;
  default:            CDASolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::set_par( idx_type par ,
						 double value )
{
 switch( par ) {
  case( dblMaxTime ):     f_max_time = value; break;
  case( dblPenaltyIncr ): f_pen_incr = value; break;
  case( dblPenaltyDecr ): f_pen_decr = value; break;
  default:                CDASolver::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

int RepairGeneralizedAssignmentSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intMaxIter ): return( f_max_iter );
  case( intLogVerb ): return( f_log_verb );
  case( intNRounds ): return( f_n_rounds );
  case( intChainLength ): return( f_chain_len );
  case( intChainRounds ): return( f_chain_rounds );
  case( intCandAgents ):  return( f_cand_agents );
  case( intLagIter ):     return( f_lag_iter );
  case( intStart ):       return( f_start_mode );
  case( intPrices ):      return( f_prices );
  case( intPathRelink ):  return( f_pr_iter );
  case( intElite ):       return( f_elite );
  case( intKeepElite ):   return( f_keep_elite );
  default:            return( CDASolver::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

double RepairGeneralizedAssignmentSolver::get_dbl_par( idx_type par ) const
{
 switch( par ) {
  case( dblMaxTime ):     return( f_max_time );
  case( dblPenaltyIncr ): return( f_pen_incr );
  case( dblPenaltyDecr ): return( f_pen_decr );
  default:                return( CDASolver::get_dbl_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

int RepairGeneralizedAssignmentSolver::compute( bool changedvars )
{
 if( ! f_GAB )
  throw( std::logic_error( "RepairGeneralizedAssignmentSolver::compute: "
			   "no Block" ) );

 // the mutex is given back however this method is left, the exceptions
 // included, and so is the GeneralizedAssignmentBlock, which is only read
 // here (also by the ejection chains) and hence read_lock()-ed for the
 // whole call, unless the identity of this Solver owns it already: one that
 // cannot be locked is reported by the return value
 std::unique_lock< Solver > self( *this );
 BlockLock lck( f_Block , f_id , true );
 if( ! lck )
  return( kBlockLocked );

 f_start = std::chrono::steady_clock::now();
 f_moves = 0;
 f_stop_iter = f_stop_time = false;
 f_has_sol = false;
 f_value = Inf< double >();
 v_sol.clear();

 auto elapsed = [ this ]() {
  return( std::chrono::duration< double >(
	    std::chrono::steady_clock::now() - f_start ).count() );
  };

 if( ! read_instance() ) {
  f_time = elapsed();
  if( f_log && ( f_log_verb > 0 ) )
   *f_log << "RepairGeneralizedAssignmentSolver: the fixings are infeasible"
	  << std::endl;
  return( kInfeasible );
  }

 // the pool of the path relinking, filled by record() and the chains; with
 // intKeepElite the one of the previous call, if of the same size, less the
 // assignments that the fixings of this one forbid
 if( ( f_pr_iter > 0 ) && ( f_elite > 0 ) ) {
  const bool keep = f_keep_elite && ( f_nelite > 0 ) &&
                    ( v_eval.size() == std::size_t( f_elite ) ) &&
                    ( v_elite.size() == std::size_t( f_elite ) * f_N );
  if( keep )
   filter_elite();
  else {
   f_nelite = 0;
   v_eval.assign( f_elite , 0 );
   v_elite.resize( std::size_t( f_elite ) * f_N );
   }
  f_pr_next = 0;
  v_diff.resize( f_N );
  }
 else {
  f_nelite = 0;
  f_pr_next = 0;
  v_eval.clear();
  }

 const bool started = ( f_start_mode > 0 ) && place_start();
 construct();
 record();

 // a feasible start goes to the ejection chains at once
 const bool improve = started && f_has_sol && ( f_chain_len > 0 );

 // the repair, then the rounds on the penalized cost, whose weights start
 // from the cost of a unit of resource in the instance, then those over
 // the ejection chains
 if( ( improve || local_search( {} ) ) &&
     ( ( f_n_rounds > 0 ) || ( f_chain_len > 0 ) ) && ( f_M > 1 ) ) {
  double sc = 0;
  double sa = 0;
  for( Index k = 0 ; k < f_M * f_N ; ++k )
   if( v_fix[ k ] != 1 ) {
    sc += std::abs( v_C[ k ] );
    sa += std::abs( v_A[ k ] );
    }
  const double a0 = ( sa > 0 ) && ( sc > 0 ) ? sc / sa : 1;

  std::vector< double > alpha( f_M , a0 );
  bool go = true;
  for( int r = 0 ; ( ! improve ) && ( r < f_n_rounds ) ; ++r ) {
   if( ! local_search( alpha ) ) {
    go = false;
    break;
    }
   update_weights( alpha );
   }

  if( go && ( f_chain_len > 0 ) ) {
   if( f_log && ( f_log_verb > 0 ) ) {
    *f_log << "RepairGeneralizedAssignmentSolver: before the ejection "
	   << "chains ";
    if( f_has_sol )
     *f_log << "cost = " << f_value;
    else
     *f_log << "no feasible assignment";
    *f_log << ", " << f_moves << " moves" << std::endl;
    }
   chain_phase( alpha );
   }
  }

 f_time = elapsed();

 if( f_log && ( f_log_verb > 0 ) ) {
  *f_log << "RepairGeneralizedAssignmentSolver: ";
  if( f_has_sol )
   *f_log << "cost = " << f_value;
  else
   *f_log << "no feasible assignment";
  *f_log << ", " << f_moves << " moves, " << f_time << " s" << std::endl;
  }

 if( f_stop_time )
  return( kStopTime );
 if( f_stop_iter )
  return( kStopIter );
 return( f_has_sol ? kLowPrecision : kError );

 }  // end( RepairGeneralizedAssignmentSolver::compute )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::get_var_solution(
						      Configuration * solc )
{
 if( ! f_has_sol )
  throw( std::logic_error( "RepairGeneralizedAssignmentSolver::"
			   "get_var_solution: no solution" ) );

 std::vector< double > x( f_N );
 for( Index i = 0 ; i < f_M ; ++i ) {
  for( Index j = 0 ; j < f_N ; ++j )
   x[ j ] = ( v_sol[ j ] == i ) ? 1 : 0;
  f_GAB->get_knapsack( i )->set_x( x.cbegin() );
  }
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

bool RepairGeneralizedAssignmentSolver::read_instance( void )
{
 f_M = f_GAB->get_NAgents();
 f_N = f_GAB->get_NJobs();

 v_C = f_GAB->get_Costs();
 v_A.resize( f_M * f_N );
 v_B.resize( f_M );
 v_tol.resize( f_M );
 v_guide.assign( f_M * f_N , 0 );
 v_fix.assign( f_M * f_N , 0 );

 for( Index i = 0 ; i < f_M ; ++i ) {
  const auto bkb = f_GAB->get_knapsack( i );
  if( bkb->get_NItems() != f_N )
   throw( std::logic_error( "RepairGeneralizedAssignmentSolver::"
			    "read_instance: a sub-Block does not have one "
			    "item for each job" ) );

  v_B[ i ] = bkb->get_Capacity();
  v_tol[ i ] = kEps * std::max( 1.0 , std::abs( v_B[ i ] ) );
  std::copy( bkb->get_Weights().begin() , bkb->get_Weights().end() ,
	     v_A.begin() + i * f_N );

  // the fixings are those of the sub-Block and those of the ColVariable,
  // which whoever fixes them without a Modification leaves there alone
  const bool hasvar = bkb->get_number_static_variables() > 0;
  const auto & fxd = bkb->get_fxd();
  for( Index j = 0 ; j < f_N ; ++j ) {
   const auto k = i * f_N + j;
   const double x = hasvar ? bkb->get_x( j ) : 0;
   unsigned char f = ( j < fxd.size() ) ? fxd[ j ] : 0;
   if( ( ! f ) && hasvar && bkb->get_Var( j )->is_fixed() )
    f = ( x >= 0.5 ) ? 2 : 1;
   v_fix[ k ] = f;
   v_guide[ k ] = f ? ( f == 2 ? 1 : 0 ) : std::clamp( x , 0.0 , 1.0 );
   }
  }

 // the jobs fixed to an agent, which must be one, and those that can go
 // nowhere
 v_asg.assign( f_N , Inf< Index >() );
 v_forced.assign( f_N , 0 );
 v_load.assign( f_M , 0 );
 for( Index j = 0 ; j < f_N ; ++j ) {
  Index nallowed = 0;
  for( Index i = 0 ; i < f_M ; ++i ) {
   const auto f = v_fix[ i * f_N + j ];
   if( f == 2 ) {
    if( v_forced[ j ] )
     return( false );
    v_forced[ j ] = 1;
    v_asg[ j ] = i;
    v_load[ i ] += v_A[ i * f_N + j ];
    }
   if( f != 1 )
    ++nallowed;
   }
  if( ! nallowed )
   return( false );
  }

 return( feasible() );

 }  // end( RepairGeneralizedAssignmentSolver::read_instance )

/*--------------------------------------------------------------------------*/

bool RepairGeneralizedAssignmentSolver::place_start( void )
{
 // the start given by set_start(), or else the assignment the Variable hold
 const std::vector< Index > * st = & v_given;
 if( v_given.size() != f_N ) {
  v_start.assign( f_N , Inf< Index >() );
  for( Index i = 0 ; i < f_M ; ++i ) {
   const auto bkb = f_GAB->get_knapsack( i );
   if( bkb->get_number_static_variables() == 0 )
    return( false );
   for( Index j = 0 ; j < f_N ; ++j )
    if( bkb->get_x( j ) >= 0.5 ) {
     if( v_start[ j ] != Inf< Index >() )
      return( false );
     v_start[ j ] = i;
     }
   }
  for( Index j = 0 ; j < f_N ; ++j )
   if( v_start[ j ] == Inf< Index >() )
    return( false );
  st = & v_start;
  }

 // the jobs the fixings allow where the start puts them; the others are
 // left to the construction
 for( Index j = 0 ; j < f_N ; ++j ) {
  const Index i = ( *st )[ j ];
  if( v_forced[ j ] || ( i >= f_M ) || ( ! allowed( i , j ) ) )
   continue;
  v_asg[ j ] = i;
  v_load[ i ] += v_A[ i * f_N + j ];
  }

 return( true );

 }  // end( RepairGeneralizedAssignmentSolver::place_start )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::construct( void )
{
 // the key of job j for agent i, which puts a larger guide before any
 // difference of cost
 std::vector< double > lambda( f_N , 0 );
 std::vector< double > regret( f_N , 0 );
 std::vector< Index > order;
 order.reserve( f_N );

 for( Index j = 0 ; j < f_N ; ++j ) {
  if( v_asg[ j ] != Inf< Index >() )  // fixed, or placed by the start
   continue;

  double cmin = Inf< double >();
  double cmax = - Inf< double >();
  for( Index i = 0 ; i < f_M ; ++i )
   if( allowed( i , j ) ) {
    cmin = std::min( cmin , v_C[ i * f_N + j ] );
    cmax = std::max( cmax , v_C[ i * f_N + j ] );
    }
  lambda[ j ] = cmax - cmin + 1;

  double k1 = Inf< double >();
  double k2 = Inf< double >();
  for( Index i = 0 ; i < f_M ; ++i )
   if( allowed( i , j ) ) {
    const double k = v_C[ i * f_N + j ] - lambda[ j ] * v_guide[ i * f_N + j ];
    if( k < k1 ) {
     k2 = k1;
     k1 = k;
     }
    else
     k2 = std::min( k2 , k );
    }
  regret[ j ] = k2 - k1;  // + Inf with only one agent
  order.push_back( j );
  }

 std::stable_sort( order.begin() , order.end() ,
		   [ & regret ]( Index a , Index b ) {
		    return( regret[ a ] > regret[ b ] ); } );

 // each job to the agent of smallest key that has room for it, or to the
 // one whose capacity it exceeds least
 for( const auto j : order ) {
  Index best = Inf< Index >();
  double bkey = Inf< double >();
  Index least = Inf< Index >();
  double lex = Inf< double >();
  double lcost = Inf< double >();
  for( Index i = 0 ; i < f_M ; ++i ) {
   if( ! allowed( i , j ) )
    continue;
   const auto k = i * f_N + j;
   const double load = v_load[ i ] + v_A[ k ];
   if( load <= v_B[ i ] + v_tol[ i ] ) {
    const double key = v_C[ k ] - lambda[ j ] * v_guide[ k ];
    if( key < bkey ) {
     bkey = key;
     best = i;
     }
    }
   else
    if( best == Inf< Index >() ) {
     const double ex = excess( i , load ) - excess( i , v_load[ i ] );
     if( ( ex < lex - kEps ) ||
	 ( ( ex <= lex + kEps ) && ( v_C[ k ] < lcost ) ) ) {
      lex = ex;
      lcost = v_C[ k ];
      least = i;
      }
     }
   }

  const Index i = ( best != Inf< Index >() ) ? best : least;
  v_asg[ j ] = i;
  v_load[ i ] += v_A[ i * f_N + j ];
  }

 f_cost = 0;
 for( Index j = 0 ; j < f_N ; ++j )
  f_cost += v_C[ v_asg[ j ] * f_N + j ];

 }  // end( RepairGeneralizedAssignmentSolver::construct )

/*--------------------------------------------------------------------------*/

bool RepairGeneralizedAssignmentSolver::local_search(
				       const std::vector< double > & alpha )
{
 const bool lex = alpha.empty();

 // the change of the excess, and of the penalty, of agent i when its load
 // moves by delta
 auto d_ex = [ this ]( Index i , double delta ) {
  return( excess( i , v_load[ i ] + delta ) - excess( i , v_load[ i ] ) );
  };
 auto d_pen = [ & ]( Index i , double delta ) {
  return( lex ? 0 : alpha[ i ] * d_ex( i , delta ) );
  };

 for( ;; ) {
  if( out_of_limits() )
   return( false );

  // the best move: kind 0 = shift of job j to agent h, 1 = swap of jobs j
  // and h; lexicographic on ( be , bc ), on bc alone when penalized
  int kind = -1;
  Index mj = 0;
  Index mh = 0;
  double be = 0;
  double bc = lex ? 0 : - kEps;

  auto better = [ & ]( double de , double dc ) {
   if( ! lex )
    return( dc < bc );
   return( ( de < be - kEps ) ||
           ( ( de <= be + kEps ) && ( dc < bc - kEps ) ) );
   };

  for( Index j = 0 ; j < f_N ; ++j ) {
   if( v_forced[ j ] )
    continue;
   const Index i = v_asg[ j ];
   const double aij = v_A[ i * f_N + j ];
   const double cij = v_C[ i * f_N + j ];
   const double ei = lex ? d_ex( i , - aij ) : 0;
   const double pi = d_pen( i , - aij );
   for( Index h = 0 ; h < f_M ; ++h ) {
    if( ( h == i ) || ( ! allowed( h , j ) ) )
     continue;
    const double ahj = v_A[ h * f_N + j ];
    const double dc = v_C[ h * f_N + j ] - cij;
    const double de = lex ? ei + d_ex( h , ahj ) : 0;
    const double dv = lex ? dc : dc + pi + d_pen( h , ahj );
    if( better( de , dv ) ) {
     kind = 0;
     mj = j;
     mh = h;
     be = de;
     bc = dv;
     }
    }
   }

  if( kind < 0 )
   for( Index j = 0 ; j < f_N ; ++j ) {
    if( v_forced[ j ] )
     continue;
    const Index i = v_asg[ j ];
    for( Index l = j + 1 ; l < f_N ; ++l ) {
     const Index h = v_asg[ l ];
     if( v_forced[ l ] || ( h == i ) || ( ! allowed( h , j ) ) ||
	 ( ! allowed( i , l ) ) )
      continue;
     const double di = v_A[ i * f_N + l ] - v_A[ i * f_N + j ];
     const double dh = v_A[ h * f_N + j ] - v_A[ h * f_N + l ];
     const double dc = v_C[ h * f_N + j ] + v_C[ i * f_N + l ]
                       - v_C[ i * f_N + j ] - v_C[ h * f_N + l ];
     const double de = lex ? d_ex( i , di ) + d_ex( h , dh ) : 0;
     const double dv = lex ? dc : dc + d_pen( i , di ) + d_pen( h , dh );
     if( better( de , dv ) ) {
      kind = 1;
      mj = j;
      mh = l;
      be = de;
      bc = dv;
      }
     }
    }

  if( kind < 0 )  // a local optimum
   return( true );

  if( kind == 0 ) {
   const Index i = v_asg[ mj ];
   v_load[ i ] -= v_A[ i * f_N + mj ];
   v_load[ mh ] += v_A[ mh * f_N + mj ];
   f_cost += v_C[ mh * f_N + mj ] - v_C[ i * f_N + mj ];
   v_asg[ mj ] = mh;
   }
  else {
   const Index i = v_asg[ mj ];
   const Index h = v_asg[ mh ];
   v_load[ i ] += v_A[ i * f_N + mh ] - v_A[ i * f_N + mj ];
   v_load[ h ] += v_A[ h * f_N + mj ] - v_A[ h * f_N + mh ];
   f_cost += v_C[ h * f_N + mj ] + v_C[ i * f_N + mh ]
             - v_C[ i * f_N + mj ] - v_C[ h * f_N + mh ];
   v_asg[ mj ] = h;
   v_asg[ mh ] = i;
   }

  ++f_moves;
  record();
  }
 }  // end( RepairGeneralizedAssignmentSolver::local_search )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::update_weights(
					     std::vector< double > & alpha )
{
 if( feasible() )
  for( auto & a : alpha )
   a *= f_pen_decr;
 else
  for( Index i = 0 ; i < f_M ; ++i )
   if( v_load[ i ] > v_B[ i ] + v_tol[ i ] )
    alpha[ i ] *= f_pen_incr;
 }

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::chain_phase(
					     std::vector< double > & alpha )
{
 chain_prepare();

 // from the best feasible assignment, if any
 if( f_has_sol )
  v_asg = v_sol;

 if( ! chain_rounds( alpha ) )
  return;

 if( ( ! v_eval.empty() ) && f_has_sol ) {
  if( f_log && ( f_log_verb > 0 ) )
   *f_log << "RepairGeneralizedAssignmentSolver: before the path relinking "
	  << "cost = " << f_value << ", " << f_moves << " moves" << std::endl;
  path_relink( alpha );
  }
 }  // end( RepairGeneralizedAssignmentSolver::chain_phase )

/*--------------------------------------------------------------------------*/

bool RepairGeneralizedAssignmentSolver::chain_rounds(
					     std::vector< double > & alpha )
{
 for( int r = 0 ; r < f_chain_rounds ; ++r ) {
  // the loads, the cost and the job lists afresh, those kept along the
  // moves drifting
  v_load.assign( f_M , 0 );
  v_acnt.assign( f_M , 0 );
  f_cost = 0;
  for( Index j = 0 ; j < f_N ; ++j ) {
   const Index i = v_asg[ j ];
   v_load[ i ] += v_A[ i * f_N + j ];
   f_cost += v_C[ i * f_N + j ];
   v_apos[ j ] = v_acnt[ i ];
   v_ajobs[ i * f_N + v_acnt[ i ]++ ] = j;
   }

  if( ! chain_search( alpha ) )
   return( false );

  // a feasible local optimum goes to the pool
  if( ( ! v_eval.empty() ) && feasible() ) {
   double c = 0;
   for( Index j = 0 ; j < f_N ; ++j )
    c += v_C[ v_asg[ j ] * f_N + j ];
   offer( c );
   }

  update_weights( alpha );
  }

 return( true );

 }  // end( RepairGeneralizedAssignmentSolver::chain_rounds )

/*--------------------------------------------------------------------------*/

bool RepairGeneralizedAssignmentSolver::path_relink(
					     std::vector< double > & alpha )
{
 // the change of the penalty of agent i when its load moves by delta
 auto pen = [ & ]( Index i , double delta ) {
  return( alpha[ i ] * ( excess( i , v_load[ i ] + delta )
			 - excess( i , v_load[ i ] ) ) );
  };

 // job j to agent h, keeping the loads and the cost
 auto shift = [ this ]( Index j , Index h ) {
  const Index i = v_asg[ j ];
  v_load[ i ] -= v_A[ i * f_N + j ];
  v_load[ h ] += v_A[ h * f_N + j ];
  f_cost += v_C[ h * f_N + j ] - v_C[ i * f_N + j ];
  v_asg[ j ] = h;
  };

 for( int it = 0 ; it < f_pr_iter ; ++it ) {
  if( out_of_limits() )
   return( false );

  // the next assignment of the pool that differs from the best one in two
  // jobs at least, the jobs where they differ in v_diff
  Index e = Inf< Index >();
  Index nd = 0;
  for( Index t = 0 ; t < f_nelite ; ++t ) {
   const Index q = ( f_pr_next + t ) % f_nelite;
   const Index * const s = v_elite.data() + q * f_N;
   nd = 0;
   for( Index j = 0 ; j < f_N ; ++j )
    if( s[ j ] != v_sol[ j ] )
     v_diff[ nd++ ] = j;
   if( nd >= 2 ) {
    e = q;
    break;
    }
   }
  if( e == Inf< Index >() )  // nothing to relink
   return( true );
  f_pr_next = ( e + 1 ) % f_nelite;

  const Index * const se = v_elite.data() + e * f_N;
  std::copy( se , se + f_N , v_asg.begin() );
  v_load.assign( f_M , 0 );
  f_cost = 0;
  for( Index j = 0 ; j < f_N ; ++j ) {
   v_load[ v_asg[ j ] ] += v_A[ v_asg[ j ] * f_N + j ];
   f_cost += v_C[ v_asg[ j ] * f_N + j ];
   }

  // the walk toward the best one, each step the move of least change of
  // the penalized cost, up to the point before the best one; bs steps lead
  // to the point of least penalized cost
  double P = 0;
  double bP = Inf< double >();
  Index bs = 0;
  for( Index s = 0 ; s + 1 < nd ; ++s ) {
   Index bq = s;
   double bd = Inf< double >();
   for( Index q = s ; q < nd ; ++q ) {
    const Index j = v_diff[ q ];
    const Index i = v_asg[ j ];
    const Index h = v_sol[ j ];
    const double d = v_C[ h * f_N + j ] - v_C[ i * f_N + j ]
                     + pen( i , - v_A[ i * f_N + j ] )
                     + pen( h , v_A[ h * f_N + j ] );
    if( d < bd ) {
     bd = d;
     bq = q;
     }
    }
   std::swap( v_diff[ s ] , v_diff[ bq ] );
   shift( v_diff[ s ] , v_sol[ v_diff[ s ] ] );
   P += bd;
   if( P < bP ) {
    bP = P;
    bs = s + 1;
    }
   }

  // back to the point after bs steps
  for( Index s = nd - 1 ; s > bs ; ) {
   --s;
   shift( v_diff[ s ] , se[ v_diff[ s ] ] );
   }

  record();
  if( ! chain_rounds( alpha ) )
   return( false );
  }

 return( true );

 }  // end( RepairGeneralizedAssignmentSolver::path_relink )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::offer( double cost )
{
 if( v_eval.empty() )  // no path relinking
  return;

 const double tol = kEps * std::max( 1.0 , std::abs( cost ) );
 Index worst = 0;
 for( Index q = 0 ; q < f_nelite ; ++q ) {
  if( std::abs( v_eval[ q ] - cost ) <= tol ) {
   const Index * const s = v_elite.data() + q * f_N;
   if( std::equal( s , s + f_N , v_asg.begin() ) )  // there already
    return;
   }
  if( v_eval[ q ] > v_eval[ worst ] )
   worst = q;
  }

 Index q = f_nelite;
 if( f_nelite < v_eval.size() )
  ++f_nelite;
 else {
  if( cost >= v_eval[ worst ] - tol )
   return;
  q = worst;
  }

 std::copy( v_asg.begin() , v_asg.end() , v_elite.begin() + q * f_N );
 v_eval[ q ] = cost;

 }  // end( RepairGeneralizedAssignmentSolver::offer )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::filter_elite( void )
{
 Index n = 0;
 for( Index q = 0 ; q < f_nelite ; ++q ) {
  const Index * const s = v_elite.data() + q * f_N;
  bool ok = true;
  for( Index j = 0 ; ok && ( j < f_N ) ; ++j )
   ok = ( s[ j ] < f_M ) && allowed( s[ j ] , j ) &&
        ( ( ! v_forced[ j ] ) || ( s[ j ] == v_asg[ j ] ) );
  if( ! ok )
   continue;
  // the cost again, those of the instance having possibly changed since
  // [see GeneralizedAssignmentBlock::chg_costs()]
  double c = 0;
  for( Index j = 0 ; j < f_N ; ++j )
   c += v_C[ s[ j ] * f_N + j ];
  if( n != q )
   std::copy( s , s + f_N , v_elite.begin() + n * f_N );
  v_eval[ n ] = c;
  ++n;
  }
 f_nelite = n;

 }  // end( RepairGeneralizedAssignmentSolver::filter_elite )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::chain_prepare( void )
{
 // the costs in the Objective of the sub-Block, which are the Lagrangian
 // ones if they differ from those of the GeneralizedAssignmentBlock
 v_rc.resize( f_M * f_N );
 bool lagr = false;
 for( Index i = 0 ; i < f_M ; ++i ) {
  const auto bkb = f_GAB->get_knapsack( i );
  const auto & P = bkb->get_Profits();
  const double sgn = ( bkb->get_objective_sense() == Objective::eMax )
                     ? -1 : 1;
  for( Index j = 0 ; j < f_N ; ++j ) {
   const auto k = i * f_N + j;
   v_rc[ k ] = ( j < P.size() ) ? sgn * P[ j ] : v_C[ k ];
   if( std::abs( v_rc[ k ] - v_C[ k ] ) >
       kEps * std::max( 1.0 , std::abs( v_C[ k ] ) ) )
    lagr = true;
   }
  }

 // or the costs out of the multipliers of the Constraint "assign", if any
 if( f_prices > 0 )
  if( const auto asg = f_GAB->get_static_constraint_v< FRowConstraint >(
							       "assign" ) ;
      asg && ( asg->size() == f_N ) &&
      std::any_of( asg->begin() , asg->end() , []( const auto & c ) {
		    return( c.get_dual() != 0 ); } ) ) {
   for( Index i = 0 ; i < f_M ; ++i )
    for( Index j = 0 ; j < f_N ; ++j )
     v_rc[ i * f_N + j ] = v_C[ i * f_N + j ] + ( *asg )[ j ].get_dual();
   lagr = true;
   }

 // the price v of the capacity of each agent
 std::vector< double > v( f_M , 0 );
 std::vector< Index > idx;
 idx.reserve( std::max( f_M , f_N ) );

 if( lagr )
  // the dual of the capacity in the continuous knapsack of each agent with
  // the Lagrangian costs: the ratio of the item that does not fit whole,
  // the items being taken by increasing (negative) cost per resource
  for( Index i = 0 ; i < f_M ; ++i ) {
   double room = v_B[ i ];
   idx.clear();
   for( Index j = 0 ; j < f_N ; ++j ) {
    const auto k = i * f_N + j;
    if( v_forced[ j ] ) {
     if( v_fix[ k ] == 2 )
      room -= v_A[ k ];
     continue;
     }
    if( allowed( i , j ) && ( v_rc[ k ] < 0 ) ) {
     if( v_A[ k ] > 0 )
      idx.push_back( j );
     else
      room -= v_A[ k ];
     }
    }
   const double * const l = v_rc.data() + i * f_N;
   const double * const a = v_A.data() + i * f_N;
   std::sort( idx.begin() , idx.end() , [ l , a ]( Index p , Index q ) {
     return( l[ p ] / a[ p ] < l[ q ] / a[ q ] ); } );
   for( const auto j : idx ) {
    if( a[ j ] > room ) {
     v[ i ] = - l[ j ] / a[ j ];
     break;
     }
    room -= a[ j ];
    }
   }
 else
  if( f_lag_iter > 0 ) {
   // a subgradient method on the relaxation of the capacities, maximizing
   // sum_j min_i { C_ij + v_i A_ij } - sum_i v_i B_i over v >= 0, with the
   // step of Polyak toward the cost of the best assignment found
   double ub = f_value;
   if( ! f_has_sol ) {
    ub = 0;
    for( Index j = 0 ; j < f_N ; ++j ) {
     double cm = 0;
     for( Index i = 0 ; i < f_M ; ++i )
      if( allowed( i , j ) )
       cm = std::max( cm , std::abs( v_C[ i * f_N + j ] ) );
     ub += cm;
     }
    }

   std::vector< double > g( f_M );
   std::vector< double > vb( f_M , 0 );
   double best = - Inf< double >();
   double theta = 2;
   int noimp = 0;
   for( int it = 0 ; it < f_lag_iter ; ++it ) {
    double lv = 0;
    for( Index i = 0 ; i < f_M ; ++i ) {
     lv -= v[ i ] * v_B[ i ];
     g[ i ] = - v_B[ i ];
     }
    for( Index j = 0 ; j < f_N ; ++j ) {
     Index bi = Inf< Index >();
     double bv = Inf< double >();
     for( Index i = 0 ; i < f_M ; ++i ) {
      const auto k = i * f_N + j;
      if( v_forced[ j ] ? ( v_fix[ k ] != 2 ) : ( ! allowed( i , j ) ) )
       continue;
      const double rv = v_C[ k ] + v[ i ] * v_A[ k ];
      if( rv < bv ) {
       bv = rv;
       bi = i;
       }
      }
     lv += bv;
     g[ bi ] += v_A[ bi * f_N + j ];
     }

    if( lv > best + kEps * std::max( 1.0 , std::abs( best ) ) ) {
     best = lv;
     vb = v;
     noimp = 0;
     }
    else
     if( ++noimp >= 10 ) {
      theta /= 2;
      noimp = 0;
      }

    double nn = 0;
    for( Index i = 0 ; i < f_M ; ++i )
     if( ( v[ i ] > 0 ) || ( g[ i ] > 0 ) )
      nn += g[ i ] * g[ i ];
    if( ( nn <= 0 ) || ( ub <= lv ) || out_of_limits() )
     break;

    const double step = theta * ( ub - lv ) / nn;
    for( Index i = 0 ; i < f_M ; ++i )
     v[ i ] = std::max( 0.0 , v[ i ] + step * g[ i ] );
    }

   v = vb;
   }

 for( Index i = 0 ; i < f_M ; ++i )
  for( Index j = 0 ; j < f_N ; ++j )
   v_rc[ i * f_N + j ] += v[ i ] * v_A[ i * f_N + j ];

 // the candidate list of each free job: its allowed agents of smallest
 // reduced cost, and the two least costs among them
 f_K = ( ( f_cand_agents <= 0 ) || ( Index( f_cand_agents ) > f_M ) )
       ? f_M : Index( f_cand_agents );
 v_cand.assign( f_N * f_K , 0 );
 v_ncand.assign( f_N , 0 );
 v_cheap.assign( f_N , Inf< Index >() );
 v_cheap1.assign( f_N , Inf< double >() );
 v_cheap2.assign( f_N , Inf< double >() );
 for( Index j = 0 ; j < f_N ; ++j ) {
  if( v_forced[ j ] )
   continue;
  idx.clear();
  for( Index i = 0 ; i < f_M ; ++i )
   if( allowed( i , j ) )
    idx.push_back( i );
  const Index nc = std::min( f_K , Index( idx.size() ) );
  const double * const r = v_rc.data();
  const Index n = f_N;
  std::partial_sort( idx.begin() , idx.begin() + nc , idx.end() ,
		     [ r , n , j ]( Index p , Index q ) {
		      return( r[ p * n + j ] < r[ q * n + j ] ); } );
  v_ncand[ j ] = nc;
  for( Index m = 0 ; m < nc ; ++m ) {
   const Index i = idx[ m ];
   v_cand[ j * f_K + m ] = i;
   const double c = v_C[ i * f_N + j ];
   if( c < v_cheap1[ j ] ) {
    v_cheap2[ j ] = v_cheap1[ j ];
    v_cheap1[ j ] = c;
    v_cheap[ j ] = i;
    }
   else
    v_cheap2[ j ] = std::min( v_cheap2[ j ] , c );
   }
  }

 // the job lists of the agents and the room for the chains
 v_ajobs.assign( f_M * f_N , 0 );
 v_acnt.assign( f_M , 0 );
 v_apos.assign( f_N , 0 );
 v_inchain.assign( f_M , 0 );
 const auto len = std::size_t( std::min( Index( f_chain_len ) , f_N ) ) + 1;
 v_pj.assign( len , 0 );
 v_pa.assign( len , 0 );
 v_bj.assign( len , 0 );
 v_ba.assign( len , 0 );
 f_next = 0;

 }  // end( RepairGeneralizedAssignmentSolver::chain_prepare )

/*--------------------------------------------------------------------------*/

bool RepairGeneralizedAssignmentSolver::chain_search(
				       const std::vector< double > & alpha )
{
 const Index L = std::min( Index( f_chain_len ) , f_N );

 // the change of the penalty of agent i when its load moves by delta
 auto pen = [ & ]( Index i , double delta ) {
  return( alpha[ i ] * ( excess( i , v_load[ i ] + delta )
			 - excess( i , v_load[ i ] ) ) );
  };

 // the least change of cost of job j leaving agent t for another agent of
 // its candidate list
 auto away = [ this ]( Index j , Index t ) {
  return( ( v_cheap[ j ] != t ? v_cheap1[ j ] : v_cheap2[ j ] )
	  - v_C[ t * f_N + j ] );
  };

 for( ;; ) {
  bool moved = false;
  for( Index s = 0 ; s < f_N ; ++s ) {
   if( out_of_limits() )
    return( false );

   const Index j1 = ( f_next + s ) % f_N;
   if( v_forced[ j1 ] )
    continue;

   const Index i1 = v_asg[ j1 ];
   const double a11 = v_A[ i1 * f_N + j1 ];
   const double c11 = v_C[ i1 * f_N + j1 ];
   const double p1 = pen( i1 , - a11 );
   const Index * const c1 = v_cand.data() + j1 * f_K;

   // the best chain of j1: its length, the agent it ends on, its value
   Index bk = 0;
   Index bt = 0;
   double bv = - kEps * std::max( 1.0 , std::abs( f_cost ) );

   // the shifts of j1
   for( Index m = 0 ; m < v_ncand[ j1 ] ; ++m ) {
    const Index t = c1[ m ];
    if( t == i1 )
     continue;
    const double tv = v_C[ t * f_N + j1 ] - c11 + p1
                      + pen( t , v_A[ t * f_N + j1 ] );
    if( tv < bv ) {
     bv = tv;
     bk = 1;
     bt = t;
     v_bj[ 0 ] = j1;
     v_ba[ 0 ] = i1;
     }
    }

   // the chains of two jobs or more, out of each agent of the list of j1
   v_inchain[ i1 ] = 1;
   v_pj[ 0 ] = j1;
   v_pa[ 0 ] = i1;
   for( Index m = 0 ; ( L > 1 ) && ( m < v_ncand[ j1 ] ) ; ++m ) {
    Index t = c1[ m ];
    if( t == i1 )
     continue;

    // the job of t that j1 ejects
    Index jn = Inf< Index >();
    double sn = Inf< double >();
    double dn = 0;
    const double cj = v_C[ t * f_N + j1 ] - c11;
    const double aj = v_A[ t * f_N + j1 ];
    for( Index q = 0 ; q < v_acnt[ t ] ; ++q ) {
     const Index jq = v_ajobs[ t * f_N + q ];
     if( v_forced[ jq ] )
      continue;
     const double d = cj + pen( t , aj - v_A[ t * f_N + jq ] );
     const double sc = d + away( jq , t );
     if( sc < sn ) {
      sn = sc;
      jn = jq;
      dn = d;
      }
     }
    if( jn == Inf< Index >() )
     continue;

    v_inchain[ t ] = 1;
    v_pj[ 1 ] = jn;
    v_pa[ 1 ] = t;
    double D = dn;
    Index k = 2;
    for( ;; ) {
     // job jk is in hand, out of agent ik
     const Index jk = v_pj[ k - 1 ];
     const Index ik = v_pa[ k - 1 ];
     const double ckk = v_C[ ik * f_N + jk ];
     const Index * const ck = v_cand.data() + jk * f_K;

     // the cycle: jk to i1
     if( allowed( i1 , jk ) ) {
      const double tv = D + v_C[ i1 * f_N + jk ] - ckk
                        + pen( i1 , v_A[ i1 * f_N + jk ] - a11 );
      if( tv < bv ) {
       bv = tv;
       bk = k;
       bt = i1;
       std::copy( v_pj.begin() , v_pj.begin() + k , v_bj.begin() );
       std::copy( v_pa.begin() , v_pa.begin() + k , v_ba.begin() );
       }
      }

     // the paths: jk to an agent out of the chain
     for( Index h = 0 ; h < v_ncand[ jk ] ; ++h ) {
      const Index u = ck[ h ];
      if( v_inchain[ u ] )
       continue;
      const double tv = D + v_C[ u * f_N + jk ] - ckk + p1
                        + pen( u , v_A[ u * f_N + jk ] );
      if( tv < bv ) {
       bv = tv;
       bk = k;
       bt = u;
       std::copy( v_pj.begin() , v_pj.begin() + k , v_bj.begin() );
       std::copy( v_pa.begin() , v_pa.begin() + k , v_ba.begin() );
       }
      }

     if( k >= L )
      break;

     // the greedy step: the agent out of the chain and its job that jk
     // ejects
     Index tn = Inf< Index >();
     jn = Inf< Index >();
     sn = Inf< double >();
     for( Index h = 0 ; h < v_ncand[ jk ] ; ++h ) {
      const Index u = ck[ h ];
      if( v_inchain[ u ] )
       continue;
      const double cu = D + v_C[ u * f_N + jk ] - ckk;
      const double au = v_A[ u * f_N + jk ];
      for( Index q = 0 ; q < v_acnt[ u ] ; ++q ) {
       const Index jq = v_ajobs[ u * f_N + q ];
       if( v_forced[ jq ] )
	continue;
       const double d = cu + pen( u , au - v_A[ u * f_N + jq ] );
       const double sc = d + away( jq , u );
       if( sc < sn ) {
	sn = sc;
	jn = jq;
	tn = u;
	dn = d;
	}
       }
      }
     if( jn == Inf< Index >() )
      break;

     v_inchain[ tn ] = 1;
     v_pj[ k ] = jn;
     v_pa[ k ] = tn;
     D = dn;
     ++k;
     }

    for( Index q = 1 ; q < k ; ++q )
     v_inchain[ v_pa[ q ] ] = 0;
    }
   v_inchain[ i1 ] = 0;

   if( bk == 0 )
    continue;

   // each job of the chain to the agent of the next one, the last to bt
   for( Index q = 0 ; q + 1 < bk ; ++q )
    chain_move( v_bj[ q ] , v_ba[ q + 1 ] );
   chain_move( v_bj[ bk - 1 ] , bt );

   ++f_moves;
   record();
   f_next = ( j1 + 1 ) % f_N;
   moved = true;
   break;
   }

  if( ! moved )  // a local optimum
   return( true );
  }
 }  // end( RepairGeneralizedAssignmentSolver::chain_search )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::chain_move( Index j , Index h )
{
 const Index i = v_asg[ j ];

 // out of the list of i, its last job taking its place
 const Index p = v_apos[ j ];
 const Index last = v_ajobs[ i * f_N + --v_acnt[ i ] ];
 v_ajobs[ i * f_N + p ] = last;
 v_apos[ last ] = p;

 v_apos[ j ] = v_acnt[ h ];
 v_ajobs[ h * f_N + v_acnt[ h ]++ ] = j;

 v_load[ i ] -= v_A[ i * f_N + j ];
 v_load[ h ] += v_A[ h * f_N + j ];
 f_cost += v_C[ h * f_N + j ] - v_C[ i * f_N + j ];
 v_asg[ j ] = h;

 }  // end( RepairGeneralizedAssignmentSolver::chain_move )

/*--------------------------------------------------------------------------*/

void RepairGeneralizedAssignmentSolver::record( void )
{
 if( f_has_sol &&
     ( f_cost >= f_value - kEps * std::max( 1.0 , std::abs( f_value ) ) ) )
  return;

 if( ! feasible() )
  return;

 // the cost is computed again, the one kept along the moves drifting
 f_cost = 0;
 for( Index j = 0 ; j < f_N ; ++j )
  f_cost += v_C[ v_asg[ j ] * f_N + j ];

 if( f_has_sol && ( f_cost >= f_value ) )
  return;

 v_sol = v_asg;
 f_value = f_cost;
 f_has_sol = true;
 offer( f_cost );

 }  // end( RepairGeneralizedAssignmentSolver::record )

/*--------------------------------------------------------------------------*/

bool RepairGeneralizedAssignmentSolver::out_of_limits( void )
{
 if( f_moves >= f_max_iter ) {
  f_stop_iter = true;
  return( true );
  }

 if( f_max_time < Inf< double >() ) {
  const std::chrono::duration< double > el =
   std::chrono::steady_clock::now() - f_start;
  if( el.count() >= f_max_time ) {
   f_stop_time = true;
   return( true );
   }
  }

 return( false );

 }  // end( RepairGeneralizedAssignmentSolver::out_of_limits )

/*--------------------------------------------------------------------------*/
/*------------ End File RepairGeneralizedAssignmentSolver.cpp --------------*/
/*--------------------------------------------------------------------------*/
