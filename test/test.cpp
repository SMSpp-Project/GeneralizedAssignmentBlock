/*--------------------------------------------------------------------------*/
/*------------------------------ File test.cpp -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of GeneralizedAssignmentBlock: constructs a
 * GeneralizedAssignmentBlock via the Block factory, checking that the module
 * links correctly and the class is registered, and then solves a small
 * instance with the RepairGeneralizedAssignmentSolver, constructed via the
 * Solver factory, free, with a job fixed to an agent and with fixings that
 * admit no feasible assignment; then, on a few random instances of type D,
 * it checks that the search over the ejection chains (RepairCfg-EC.txt)
 * gives a feasible assignment, which respects the fixed Variable and is
 * never worse than the one of the shift and swap moves alone, and that the
 * improvement of a given assignment (RepairCfg-PR.txt), from the one the
 * Variable hold and from the one set_start() gives, the latter with the
 * duals of the assignment constraints as prices, is never worse than its
 * start; finally, that a Solver that keeps its pool from a call to the next
 * (RepairCfg-KE.txt) gives at its first call what one that does not keep
 * it gives at each call, and later, also after the fixings, a feasible
 * assignment no worse than its start that respects them. In compute() the
 * RepairGeneralizedAssignmentSolver waits for a write lock of the
 * GeneralizedAssignmentBlock that another thread holds, returns
 * kBlockLocked under one of another owner in its thread, goes on under one
 * of its identity, and gives the GeneralizedAssignmentBlock back. On the
 * optimum of the small instance, is_feasible() accepts the assignment and
 * rejects it with a job on every agent and on none, out of the data and of
 * the abstract Constraint.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <chrono>

#include <cmath>

#include <cstdint>

#include <iostream>

#include <latch>

#include <thread>

#include "RepairGeneralizedAssignmentSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/
// whether the Variable of the GeneralizedAssignmentBlock hold a feasible
// assignment worth value

static bool check_solution( GeneralizedAssignmentBlock * gab , double value )
{
 const auto M = gab->get_NAgents();
 const auto N = gab->get_NJobs();
 double cost = 0;
 std::vector< double > load( M , 0 );
 for( Block::Index j = 0 ; j < N ; ++j ) {
  double sum = 0;
  for( Block::Index i = 0 ; i < M ; ++i ) {
   const double x = gab->get_x( i , j );
   sum += x;
   cost += gab->get_Cost( i , j ) * x;
   load[ i ] += gab->get_Weight( i , j ) * x;
   }
  if( std::abs( sum - 1 ) > 1e-9 )
   return( false );
  }

 for( Block::Index i = 0 ; i < M ; ++i )
  if( load[ i ] > gab->get_Capacity( i ) + 1e-9 )
   return( false );

 return( std::abs( cost - value ) <= 1e-9 );
 }

// a random integer in [ lo , hi ], the same on every platform

static std::uint64_t f_seed = 1;

static int rnd( int lo , int hi )
{
 f_seed = f_seed * 6364136223846793005ULL + 1442695040888963407ULL;
 return( lo + int( ( f_seed >> 33 ) % std::uint64_t( hi - lo + 1 ) ) );
 }

/*--------------------------------------------------------------------------*/
// a random GeneralizedAssignmentBlock of type D with m agents and n jobs:
// resources in [ 1 , 100 ], costs 111 minus the resource plus [ -10 , 10 ],
// capacities 80% of the resource of the jobs over the number of agents

static GeneralizedAssignmentBlock * type_d( Block::Index m , Block::Index n )
{
 std::vector< double > C( m * n );
 std::vector< double > A( m * n );
 std::vector< double > B( m , 0 );
 for( Block::Index k = 0 ; k < m * n ; ++k ) {
  A[ k ] = rnd( 1 , 100 );
  C[ k ] = 111 - A[ k ] + rnd( -10 , 10 );
  B[ k / n ] += A[ k ];
  }
 for( auto & b : B )
  b = std::floor( 0.8 * b / m );

 auto gab = dynamic_cast< GeneralizedAssignmentBlock * >(
	      Block::new_Block( "GeneralizedAssignmentBlock" ) );
 gab->load( m , n , std::move( C ) , std::move( A ) , std::move( B ) );
 gab->generate_abstract_variables();
 gab->generate_abstract_constraints();
 return( gab );
 }

/*--------------------------------------------------------------------------*/
// the improvement of the assignment the Variable hold, or of start if it is
// not empty, worth value: it has to give a feasible assignment no worse,
// which the Variable then hold; with start, the duals of the assignment
// constraints are set to minus the second least cost of each job, and back
// to zero afterwards

static bool improve( GeneralizedAssignmentBlock * gab ,
		     const std::string & what ,
		     RepairGeneralizedAssignmentSolver * im ,
		     const std::vector< Block::Index > & start , double value )
{
 const auto M = gab->get_NAgents();
 auto asg = gab->get_static_constraint_v< FRowConstraint >( "assign" );
 if( ! start.empty() )
  for( Block::Index j = 0 ; j < gab->get_NJobs() ; ++j ) {
   double c1 = gab->get_Cost( 0 , j );
   double c2 = c1;
   for( Block::Index i = 1 ; i < M ; ++i ) {
    const double c = gab->get_Cost( i , j );
    if( c < c1 ) {
     c2 = c1;
     c1 = c;
     }
    else
     if( ( c < c2 ) || ( c2 == c1 ) )
      c2 = c;
    }
   ( *asg )[ j ].set_dual( - c2 );
   }
 im->set_start( start );

 bool ok = true;
 const auto ri = im->compute();
 if( ( ri != Solver::kLowPrecision ) || ( ! im->has_var_solution() ) ) {
  std::cerr << what << ": status " << ri << std::endl;
  ok = false;
  }
 else {
  const double vi = im->get_var_value();
  im->get_var_solution();
  if( ! check_solution( gab , vi ) ) {
   std::cerr << what << ": no feasible assignment worth " << vi
	     << std::endl;
   ok = false;
   }
  if( vi > value + 1e-9 ) {
   std::cerr << what << ": " << vi << " from a start worth " << value
	     << std::endl;
   ok = false;
   }
  std::cout << what << ": from " << value << " to " << vi << std::endl;
  }

 for( auto & c : *asg )
  c.set_dual( 0 );
 im->set_start( {} );
 return( ok );
 }

/*--------------------------------------------------------------------------*/
// solves gab with the shift and swap moves and with the ejection chains,
// both guided by the point the Variable hold, and checks that the latter
// gives a feasible assignment no worse than the former; then it improves
// the assignment of the former, held in the Variable, and that of the
// latter, given by set_start() [see improve()]; the Variable then hold the
// last improved assignment

static bool compare( GeneralizedAssignmentBlock * gab , const char * what ,
		     const ComputeConfig * ecfg , const ComputeConfig * icfg )
{
 auto ss = dynamic_cast< RepairGeneralizedAssignmentSolver * >(
	     Solver::new_Solver( "RepairGeneralizedAssignmentSolver" ) );
 auto ec = dynamic_cast< RepairGeneralizedAssignmentSolver * >(
	     Solver::new_Solver( "RepairGeneralizedAssignmentSolver" ) );
 gab->register_Solver( ss );
 gab->register_Solver( ec );
 ec->set_ComputeConfig( ecfg );

 bool ok = true;
 const auto rs = ss->compute();
 const auto re = ec->compute();
 if( ( rs != Solver::kLowPrecision ) || ( re != Solver::kLowPrecision ) ||
     ( ! ss->has_var_solution() ) || ( ! ec->has_var_solution() ) ) {
  std::cerr << what << ": status " << rs << " and " << re << std::endl;
  ok = false;
  }
 else {
  const double vs = ss->get_var_value();
  const double ve = ec->get_var_value();
  ec->get_var_solution();
  if( ! check_solution( gab , ve ) ) {
   std::cerr << what << ": the ejection chains give no feasible assignment "
	     << "worth " << ve << std::endl;
   ok = false;
   }
  if( ve > vs + 1e-9 ) {
   std::cerr << what << ": the ejection chains give " << ve
	     << ", the shift and swap moves " << vs << std::endl;
   ok = false;
   }
  std::cout << what << ": shift and swap " << vs << ", ejection chains "
	    << ve << std::endl;

  std::vector< Block::Index > start( gab->get_NJobs() );
  for( Block::Index j = 0 ; j < gab->get_NJobs() ; ++j )
   for( Block::Index i = 0 ; i < gab->get_NAgents() ; ++i )
    if( gab->get_x( i , j ) > 0.5 )
     start[ j ] = i;

  auto im = dynamic_cast< RepairGeneralizedAssignmentSolver * >(
	      Solver::new_Solver( "RepairGeneralizedAssignmentSolver" ) );
  gab->register_Solver( im );
  im->set_ComputeConfig( icfg );
  ss->get_var_solution();
  ok &= improve( gab , std::string( what ) + " shift and swap improved" ,
		 im , {} , vs );
  ok &= improve( gab , std::string( what ) + " ejection chains improved" ,
		 im , start , ve );
  gab->unregister_Solver( im , true );
  }

 gab->unregister_Solver( ss , true );
 gab->unregister_Solver( ec , true );
 return( ok );
 }

/*--------------------------------------------------------------------------*/
// improves start, worth value, twice with the Solver of icfg, which does not
// keep its pool and has to give the same assignment both times, and with
// kp, which keeps it [see intKeepElite]: if kp has never been called it has
// to give that same assignment, and anyway a feasible one no worse than the
// start; the Variable then hold the assignment of kp

static bool keep_pool( GeneralizedAssignmentBlock * gab , const char * what ,
		       const ComputeConfig * icfg ,
		       RepairGeneralizedAssignmentSolver * kp , bool first ,
		       const std::vector< Block::Index > & start ,
		       double value )
{
 auto im = dynamic_cast< RepairGeneralizedAssignmentSolver * >(
	     Solver::new_Solver( "RepairGeneralizedAssignmentSolver" ) );
 gab->register_Solver( im );
 im->set_ComputeConfig( icfg );
 im->set_start( start );
 kp->set_start( start );

 bool ok = true;
 const auto r1 = im->compute();
 const double v1 = im->get_var_value();
 const auto r2 = im->compute();
 const double v2 = im->get_var_value();
 const auto rk = kp->compute();
 const double vk = kp->get_var_value();
 if( ( r1 != Solver::kLowPrecision ) || ( r2 != Solver::kLowPrecision ) ||
     ( rk != Solver::kLowPrecision ) || ( ! kp->has_var_solution() ) ) {
  std::cerr << what << ": status " << r1 << ", " << r2 << " and " << rk
	    << std::endl;
  ok = false;
  }
 else {
  if( v1 != v2 ) {
   std::cerr << what << ": " << v1 << " and then " << v2
	     << " with no pool kept" << std::endl;
   ok = false;
   }
  if( first && ( vk != v1 ) ) {
   std::cerr << what << ": " << vk << " with the pool kept, " << v1
	     << " without, at the first call" << std::endl;
   ok = false;
   }
  kp->get_var_solution();
  if( ! check_solution( gab , vk ) ) {
   std::cerr << what << ": no feasible assignment worth " << vk
	     << " with the pool kept" << std::endl;
   ok = false;
   }
  if( vk > value + 1e-9 ) {
   std::cerr << what << ": " << vk << " from a start worth " << value
	     << " with the pool kept" << std::endl;
   ok = false;
   }
  std::cout << what << ": from " << value << " to " << v1
	    << " with no pool kept, to " << vk << " with it" << std::endl;
  }

 im->set_start( {} );
 kp->set_start( {} );
 gab->unregister_Solver( im , true );
 return( ok );
 }

// the assignment the Variable hold, and its cost

static std::vector< Block::Index > held( GeneralizedAssignmentBlock * gab ,
					 double & cost )
{
 std::vector< Block::Index > asg( gab->get_NJobs() , 0 );
 cost = 0;
 for( Block::Index j = 0 ; j < gab->get_NJobs() ; ++j )
  for( Block::Index i = 0 ; i < gab->get_NAgents() ; ++i )
   if( gab->get_x( i , j ) > 0.5 ) {
    asg[ j ] = i;
    cost += gab->get_Cost( i , j );
    }
 return( asg );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
/*--------------------------------------------------------------------------*/
// whether the compute() of s, which returns status, waits for a write lock
// of block that another thread holds, returns kBlockLocked under one of
// another owner in this thread, goes on under one of the identity of s, and
// gives block back

static bool check_lock( Block * block , Solver * s , int status )
{
 int other = 0;  // the identity of another owner
 bool ok = true;

 // a write lock of another thread: compute() waits until it is given back
 {
  std::latch held( 1 );
  std::latch release( 1 );
  std::atomic< bool > done = false;
  bool locked = false;
  int st = Solver::kUnEval;
  std::thread holder( [ & ]() {
   locked = block->lock( & other );
   held.count_down();
   release.wait();
   if( locked )
    block->unlock( & other );
   } );
  held.wait();
  std::thread solver( [ & ]() {
   st = s->compute();
   done = true;
   } );
  std::this_thread::sleep_for( std::chrono::milliseconds( 100 ) );
  const bool waited = ! done;
  release.count_down();
  holder.join();
  solver.join();
  if( ! ( locked && waited && ( st == status ) ) ) {
   std::cerr << "lock: compute() does not wait for another thread"
	     << std::endl;
   ok = false;
   }
  }

 // a write lock of another owner in this thread
 if( block->lock( & other ) ) {
  if( s->compute() != Solver::kBlockLocked ) {
   std::cerr << "lock: no kBlockLocked under another owner" << std::endl;
   ok = false;
   }
  block->unlock( & other );
  }
 else
  ok = false;

 // a write lock of the identity of the Solver, as lent to it
 if( block->lock( s->id() ) ) {
  if( ( s->compute() != status ) || ( ! block->is_owned_by( s->id() ) ) ) {
   std::cerr << "lock: compute() does not go on under its identity"
	     << std::endl;
   ok = false;
   }
  block->unlock( s->id() );
  }
 else
  ok = false;

 // the Block is free after compute()
 if( block->lock( & other ) )
  block->unlock( & other );
 else {
  std::cerr << "lock: the Block is not given back" << std::endl;
  ok = false;
  }

 return( ok );
 }

/*--------------------------------------------------------------------------*/
// is_feasible(), out of the data and of the abstract Constraint, on the
// assignment the Variable hold, which has to be feasible, then with job 0
// on every agent and on none, which are not; the Variable are put back

static bool check_feasible( GeneralizedAssignmentBlock * gab )
{
 const auto M = gab->get_NAgents();
 std::vector< double > x0( M );
 for( Block::Index i = 0 ; i < M ; ++i )
  x0[ i ] = gab->get_x( i , 0 );

 const auto set = [ & ]( auto value ) {
  for( Block::Index i = 0 ; i < M ; ++i )
   gab->get_knapsack( i )->get_Var( 0 )->set_value( value( i ) );
  };

 bool ok = true;
 const auto expect = [ & ]( const char * what , bool feasible ) {
  for( bool abstract : { false , true } )
   if( gab->is_feasible( abstract ) != feasible ) {
    std::cerr << "is_feasible( " << abstract << " ) " << what << ": "
	      << ! feasible << std::endl;
    ok = false;
    }
  };

 expect( "on the optimum" , true );
 set( []( Block::Index ) { return( 1.0 ); } );
 expect( "with job 0 on every agent" , false );
 set( []( Block::Index ) { return( 0.0 ); } );
 expect( "with job 0 on no agent" , false );
 set( [ & ]( Block::Index i ) { return( x0[ i ] ); } );
 expect( "put back" , true );

 return( ok );
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // construct a GeneralizedAssignmentBlock via the Block factory: this
 // checks that the class is registered and the library is linked in
 auto block = Block::new_Block( "GeneralizedAssignmentBlock" );
 auto gab = dynamic_cast< GeneralizedAssignmentBlock * >( block );
 if( ! gab ) {
  std::cerr << "no GeneralizedAssignmentBlock from the Block factory"
            << std::endl;
  delete block;
  return( 1 );
  }

 // 2 agents, 3 jobs of resource 1, capacity 2 each: each job costs 1 on
 // agent 0 and 2 on agent 1, and the optimum is worth 4
 gab->load( 2 , 3 , { 1 , 1 , 1 , 2 , 2 , 2 } , { 1 , 1 , 1 , 1 , 1 , 1 } ,
            { 2 , 2 } );
 gab->generate_abstract_variables();
 gab->generate_abstract_constraints();

 auto slvr = dynamic_cast< RepairGeneralizedAssignmentSolver * >(
	       Solver::new_Solver( "RepairGeneralizedAssignmentSolver" ) );
 if( ! slvr ) {
  std::cerr << "no RepairGeneralizedAssignmentSolver from the Solver factory"
            << std::endl;
  delete block;
  return( 1 );
  }
 gab->register_Solver( slvr );

 bool ok = true;

 // free: a feasible assignment worth 4
 auto rc = slvr->compute();
 if( ( rc != Solver::kLowPrecision ) || ( ! slvr->has_var_solution() ) ||
     ( slvr->get_var_value() != 4 ) ) {
  std::cerr << "free: status " << rc << ", value " << slvr->get_var_value()
            << std::endl;
  ok = false;
  }
 else {
  slvr->get_var_solution();
  if( ! check_solution( gab , 4 ) ) {
   std::cerr << "free: the solution is not a feasible one worth 4"
             << std::endl;
   ok = false;
   }
  }

 // is_feasible() on the optimum, then with job 0 on both agents, then
 // with job 0 on no agent, out of the data and of the abstract Constraint
 ok &= check_feasible( gab );

 // the lock of the GeneralizedAssignmentBlock in compute()
 ok &= check_lock( gab , slvr , Solver::kLowPrecision );

 // the costs of agent 1 down to 0.5 by chg_costs(), in the sub-Block too:
 // two jobs go to agent 1, and the optimum is worth 2; then back to 2
 {
  const std::vector< double > half( 3 , 0.5 );
  const std::vector< double > two( 3 , 2 );
  gab->chg_costs( 1 , half );
  rc = slvr->compute();
  if( ( gab->get_Cost( 1 , 2 ) != 0.5 ) ||
      ( gab->get_knapsack( 1 )->get_Profit( 2 ) != 0.5 ) ||
      ( rc != Solver::kLowPrecision ) || ( slvr->get_var_value() != 2 ) ) {
   std::cerr << "changed costs: cost " << gab->get_Cost( 1 , 2 )
	     << ", profit " << gab->get_knapsack( 1 )->get_Profit( 2 )
	     << ", status " << rc << ", value " << slvr->get_var_value()
	     << std::endl;
   ok = false;
   }
  gab->chg_costs( 1 , two );
  }

 // job 0 fixed to agent 1: it stays there, and the optimum is still 4
 gab->get_knapsack( 1 )->fix_x( true , 0 );
 rc = slvr->compute();
 if( ( rc != Solver::kLowPrecision ) || ( slvr->get_var_value() != 4 ) ) {
  std::cerr << "fixed: status " << rc << ", value " << slvr->get_var_value()
            << std::endl;
  ok = false;
  }
 else {
  slvr->get_var_solution();
  if( ( gab->get_x( 1 , 0 ) != 1 ) || ( ! check_solution( gab , 4 ) ) ) {
   std::cerr << "fixed: the solution does not respect the fixing"
             << std::endl;
   ok = false;
   }
  }

 // job 0 fixed to both agents: infeasible
 gab->get_knapsack( 0 )->fix_x( true , 0 );
 rc = slvr->compute();
 if( ( rc != Solver::kInfeasible ) || slvr->has_var_solution() ) {
  std::cerr << "infeasible fixings: status " << rc << std::endl;
  ok = false;
  }

 gab->unregister_Solver( slvr , true );
 delete block;

 // the ejection chains against the shift and swap moves on random
 // instances of type D, free and then with two fixings that the previous
 // assignment does not satisfy: a job to another agent and a job away from
 // its agent
 auto cfg = dynamic_cast< ComputeConfig * >(
	      Configuration::deserialize( "RepairCfg-EC.txt" ) );
 auto icfg = dynamic_cast< ComputeConfig * >(
	       Configuration::deserialize( "RepairCfg-PR.txt" ) );
 auto kcfg = dynamic_cast< ComputeConfig * >(
	       Configuration::deserialize( "RepairCfg-KE.txt" ) );
 if( ( ! cfg ) || ( ! icfg ) || ( ! kcfg ) ) {
  std::cerr << "no ComputeConfig in RepairCfg-EC.txt, RepairCfg-PR.txt or "
	    << "RepairCfg-KE.txt" << std::endl;
  delete cfg;
  delete icfg;
  delete kcfg;
  return( 1 );
  }

 for( const auto & [ m , n ] : { std::pair< Block::Index , Block::Index >
				 { 5 , 30 } , { 8 , 48 } , { 10 , 60 } } ) {
  auto rg = type_d( m , n );
  const auto tag = "d" + std::to_string( m ) + "x" + std::to_string( n );
  ok &= compare( rg , tag.c_str() , cfg , icfg );

  // the Solver that keeps its pool, called on the instance free twice and
  // then after the fixings
  auto kp = dynamic_cast< RepairGeneralizedAssignmentSolver * >(
	      Solver::new_Solver( "RepairGeneralizedAssignmentSolver" ) );
  rg->register_Solver( kp );
  kp->set_ComputeConfig( kcfg );
  double sv;
  auto st = held( rg , sv );
  const auto ktag = tag + " pool kept";
  ok &= keep_pool( rg , ktag.c_str() , icfg , kp , true , st , sv );
  st = held( rg , sv );
  ok &= keep_pool( rg , ( ktag + " again" ).c_str() , icfg , kp , false ,
		   st , sv );

  Block::Index i0 = 0;
  Block::Index i1 = 0;
  for( Block::Index i = 0 ; i < m ; ++i ) {
   if( rg->get_x( i , 0 ) > 0.5 )
    i0 = i;
   if( rg->get_x( i , 1 ) > 0.5 )
    i1 = i;
   }
  const auto h0 = ( i0 + 1 ) % m;
  rg->get_knapsack( h0 )->fix_x( true , 0 );
  rg->get_knapsack( i1 )->fix_x( false , 1 );
  const auto ftag = tag + " fixed";
  ok &= compare( rg , ftag.c_str() , cfg , icfg );
  if( ( rg->get_x( h0 , 0 ) != 1 ) || ( rg->get_x( i1 , 1 ) != 0 ) ) {
   std::cerr << ftag << ": the fixings are not respected" << std::endl;
   ok = false;
   }

  st = held( rg , sv );
  ok &= keep_pool( rg , ( ftag + " pool kept" ).c_str() , icfg , kp , false ,
		   st , sv );
  if( ( rg->get_x( h0 , 0 ) != 1 ) || ( rg->get_x( i1 , 1 ) != 0 ) ) {
   std::cerr << ftag << " pool kept: the fixings are not respected"
	     << std::endl;
   ok = false;
   }
  rg->unregister_Solver( kp , true );

  delete rg;
  }

 delete cfg;
 delete icfg;
 delete kcfg;

 if( ! ok )
  return( 1 );

 std::cout << "GeneralizedAssignmentBlock: all tests passed" << std::endl;

 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File test.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
