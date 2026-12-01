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
 * never worse than the one of the shift and swap moves alone.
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

#include <cmath>

#include <cstdint>

#include <iostream>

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
// solves gab with the shift and swap moves and with the ejection chains,
// both guided by the point the Variable hold, and checks that the latter
// gives a feasible assignment no worse than the former; the Variable then
// hold the assignment of the ejection chains

static bool compare( GeneralizedAssignmentBlock * gab , const char * what ,
		     const ComputeConfig * ecfg )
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
  }

 gab->unregister_Solver( ss , true );
 gab->unregister_Solver( ec , true );
 return( ok );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- main() ----------------------------------*/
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
 if( ! cfg ) {
  std::cerr << "no ComputeConfig in RepairCfg-EC.txt" << std::endl;
  return( 1 );
  }

 for( const auto & [ m , n ] : { std::pair< Block::Index , Block::Index >
				 { 5 , 30 } , { 8 , 48 } , { 10 , 60 } } ) {
  auto rg = type_d( m , n );
  const auto tag = "d" + std::to_string( m ) + "x" + std::to_string( n );
  ok &= compare( rg , tag.c_str() , cfg );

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
  ok &= compare( rg , ftag.c_str() , cfg );
  if( ( rg->get_x( h0 , 0 ) != 1 ) || ( rg->get_x( i1 , 1 ) != 0 ) ) {
   std::cerr << ftag << ": the fixings are not respected" << std::endl;
   ok = false;
   }

  delete rg;
  }

 delete cfg;

 if( ! ok )
  return( 1 );

 std::cout << "GeneralizedAssignmentBlock: all tests passed" << std::endl;

 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File test.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
