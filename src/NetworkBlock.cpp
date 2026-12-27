/*--------------------------------------------------------------------------*/
/*--------------------- File NetworkBlock.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the NetworkBlock class.
 *
 * \author Rafael Durbano Lobato \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Ali Ghezelsoflu \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Kostas Tavlaridis-Gyparakis \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Rafael Durbano Lobato, Antonio Frangioni,
 *                      Ali Ghezelsoflu, Donato Meoli,
 *                      Kostas Tavlaridis-Gyparakis
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <map>

#include <typeinfo>

#include "NetworkBlock.h"

#include "FRowConstraint.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register NetworkData to the NetworkData factory

typedef NetworkBlock::NetworkData NetworkData;

SMSpp_insert_in_factory_cpp_0( NetworkData );

// register NetworkBlockSolution to the Solution factory
SMSpp_insert_in_factory_cpp_0( NetworkBlockSolution );

/*--------------------------------------------------------------------------*/
/*--------------------------- STATIC FUNCTIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template< class T , std::size_t K >
static void copy_multi_array( boost::multi_array< T , K > & to ,
			      const boost::multi_array< T , K > & from )
{
 std::vector< size_t > extent;
 auto shape = from.shape();
 extent.assign( shape , shape + from.num_dimensions() );
 to.resize( extent );
 to = from;
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void NetworkBlock::generate_abstract_variables( Configuration * stvv )
{
 const auto nn = get_number_nodes();
 const auto ni = get_number_intervals();

 // no node injection if the father writes the balance rows with what it
 // stands for [see set_balance_in_father()]
 if( ( nn > 1 ) && ( ! f_balance_in_father ) ) {
  // the node injection variables
  v_node_injection.resize( boost::extents[ ni ][ nn ] );
  for( Index t = 0 ; t < ni ; ++t )
   for( Index i = 0 ; i < nn ; ++i )
    v_node_injection[ t ][ i ].set_type( ColVariable::kContinuous );
  add_static_variable( v_node_injection , "s_network" );
  }
 }  // end( NetworkBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void NetworkBlock::generate_abstract_constraints( Configuration * stcc )
{
 if( constraints_generated() )  // constraints have already been generated
  return;                       // nothing to do

 // the bounds of the node injections only serve to bound them, and there
 // are none with the balance rows in the father [see
 // set_balance_in_father()]
 if( f_balance_in_father )
  return;

 const auto nn = get_number_nodes();
 const auto ni = get_number_intervals();

 // node injection bound constraints

 node_injection_bounds_const.resize( MAFRC_ext()[ nn ][ ni ] );

 for( Index t = 0 ; t < ni ; ++t )
  for( Index i = 0 ; i < nn ; ++i ) {
   node_injection_bounds_const[ i ][ t ].set_lhs(
                                               v_MinNodeInjection[ t ][ i ] );
   node_injection_bounds_const[ i ][ t ].set_rhs(
                                               v_MaxNodeInjection[ t ][ i ] );
   node_injection_bounds_const[ i ][ t ].set_variable(
                                              & v_node_injection[ t ][ i ] );
   }

 add_static_constraint( node_injection_bounds_const ,
                        "Node_Injection_Bound_Const_Network" );

 }  // end( NetworkBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

Solution * NetworkBlock::get_Solution( Configuration * csolc , bool emptys )
{
 Index wsol = 1;
 if( ( ! csolc ) && f_BlockConfig )
  csolc = f_BlockConfig->f_solution_Configuration;

 if( auto config = dynamic_cast< SimpleConfiguration< int > * >( csolc ) )
  wsol = config->f_value;

 auto sol = new_Solution();

 if( wsol & 1 )
  sol->v_node_injection.resize(
	   MAdouble_ext()[ get_number_intervals() ][ get_number_nodes() ] );

 if( ! emptys )
  sol->read( this );

 return( sol );
 }

/*--------------------------------------------------------------------------*/

NetworkBlockSolution * NetworkBlock::new_Solution( void ) const {
  return( new NetworkBlockSolution() );
  }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void NetworkBlock::deserialize( const netCDF::NcGroup & group ) {
 ::deserialize( group , f_ConstTerm , "ConstantTerm" );
 }

/*--------------------------------------------------------------------------*/

void NetworkBlock::NetworkData::deserialize( const netCDF::NcGroup & group )
{
 if( ! deserialize_local_dim( group , "NumberNodes" , f_number_nodes ) )
  f_number_nodes = 1;

 if( f_number_nodes > 1 )
  ::deserialize( group , "NodeName" , f_number_nodes , v_node_names );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- METHODS FOR R3 BLOCKS --------------------------*/
/*--------------------------------------------------------------------------*/

Block * NetworkBlock::get_R3_Block( Configuration * r3bc , Block * base ,
                                    Block * father )
{
 if( r3bc )
  return( Block::get_R3_Block( r3bc , base , father ) );
 return( UnitBlock::copy_R3_Block( this , base , father ) );
 }

/*--------------------------------------------------------------------------*/

void NetworkBlock::map_back_solution( Block * R3B , Configuration * r3bc ,
                                      Configuration * solc )
{
 if( ( ! r3bc ) && R3B && ( typeid( * R3B ) == typeid( * this ) ) )
  UnitBlock::copy_R3_solution( R3B , this , solc );
 else
  Block::map_back_solution( R3B , r3bc , solc );
 }

/*--------------------------------------------------------------------------*/

void NetworkBlock::map_forward_solution( Block * R3B , Configuration * r3bc ,
                                         Configuration * solc )
{
 if( ( ! r3bc ) && R3B && ( typeid( * R3B ) == typeid( * this ) ) )
  UnitBlock::copy_R3_solution( this , R3B , solc );
 else
  Block::map_forward_solution( R3B , r3bc , solc );
 }

/*--------------------------------------------------------------------------*/

bool NetworkBlock::map_forward_Modification( Block * R3B , c_p_Mod mod ,
                                             Configuration * r3bc ,
                                             ModParam issuePMod ,
                                             ModParam issueAMod )
{
 return( UnitBlock::copy_R3_Modification( this , R3B , mod , r3bc ,
                                          issuePMod , issueAMod ,
                                          [ this , R3B ]( c_p_Mod m ,
                                                          ModParam iPM ,
                                                          ModParam iAM ) {
   return( map_forward_physical_Modification(
            static_cast< NetworkBlock * >( R3B ) , m , iPM , iAM ) );
   } ) );
 }

/*--------------------------------------------------------------------------*/
/*---------- METHODS FOR LOADING, PRINTING & SAVING THE NetworkBlock -------*/
/*--------------------------------------------------------------------------*/

void NetworkBlock::serialize( netCDF::NcGroup& group ) const {
 Block::serialize( group );  // writes the "type" attribute, without which
                             // the group cannot be deserialize()-d back

 if( f_ConstTerm != 0 )
  ::serialize( group , "ConstantTerm" , netCDF::NcDouble() , f_ConstTerm );
 }

/*--------------------------------------------------------------------------*/

void NetworkBlock::NetworkData::serialize( netCDF::NcGroup& group ) const {
 // "NumberNodes" is written even when it is 1: its presence in the group
 // is what signals deserialize() that a NetworkData is there
 auto NumberNodes = group.addDim( "NumberNodes" , f_number_nodes );

 ::serialize( group , "NodeName" , NumberNodes , v_node_names );
 }

/*--------------------------------------------------------------------------*/

NetworkBlock::NetworkData::NetworkDataFactoryMap &
NetworkBlock::NetworkData::f_factory( void )
{
 static NetworkDataFactoryMap s_factory;
 return( s_factory );
 }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS OF NetworkBlockSolution ----------------------*/
/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::deserialize( const netCDF::NcGroup & group )
{
 // "NumberNodes" is mandatory- - - - - - - - - - - - - - - - - - - - - - - -
 deserialize_dim( group , "NumberNodes" , f_number_nodes , false );

 // "NumberInstants" is optional- - - - - - - - - - - - - - - - - - - - - - -
 if( ! deserialize_dim( group , "NumberInstants" , f_number_intervals , true )
     )
  f_number_intervals = 1;

 // deserialize the Node Injection - - - - - - - - - - - - - - - - - - - - -
 if( ! ::deserialize< double , 2 >( group , "NodeInjection" ,
                                    { f_number_intervals , f_number_nodes } ,
                                    v_node_injection , true ) ) {
  std::vector< MAdouble::index > sizes( 2 , 0 );
  v_node_injection.resize( sizes );
  }
 }  // end( NetworkBlockSolution::deserialize( NcGroup & )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::deserialize( const netCDF::NcGroup & group ,
					size_t idx )
{
 // "NumberNodes" is mandatory- - - - - - - - - - - - - - - - - - - - - - - -
 deserialize_dim( group , "NumberNodes" , f_number_nodes , false );

 // "NumberNetworks" is mandatory - - - - - - - - - - - - - - - - - - - - - -
 int nnw;
 deserialize_dim( group , "NumberNetworks" , nnw , false );
 if( idx >= nnw )
  throw( std::invalid_argument(
	                "NetworkBlockSolution::deserialize: invalid idx" ) );

 // "TotalNumberInstants" is optional - - - - - - - - - - - - - - - - - - - -
 int tni;
 size_t start;
 if( deserialize_dim( group , "TotalNumberInstants" , tni , true ) ) {
  // ... but if it is provided, then "EndInstant" is mandatory
  auto EI = group.getVar( "EndInstant" );
  if( EI.isNull() )
   throw( std::invalid_argument(
	        "NetworkBlockSolution::deserialize: missing EndInstant" ) );
  // EndInstant is an NcInt, read in an int and not in the size_t start
  int si = 0;
  if( idx > 0 ) {
   std::vector< size_t > vidx = { idx - 1 };
   EI.getVar( vidx , & si );
   }
  start = si;

  int ei;
  std::vector< size_t > vidx = { idx };
  EI.getVar( vidx , & ei );
  f_number_intervals = ei - start;
  }
 else {  // each NetworkBlockSolution covers one instant
  f_number_intervals = 1;
  start = idx;
  tni = nnw;
  }

 // deserialize the Node Injection - - - - - - - - - - - - - - - - - - - - -
 using mad2i = MAdouble::index;

 auto ncVar = group.getVar( "NodeInjection" );
 if( ncVar.isNull() ) {
  std::vector< mad2i > sizes = { 0 , 0 };
  v_node_injection.resize( sizes );
  return;
  }

 std::vector< mad2i > sizes = { f_number_intervals , f_number_nodes };
 v_node_injection.resize( sizes );

 std::vector< size_t > strt = { start , 0 };
 std::vector< size_t > cnt = { f_number_intervals , f_number_nodes };
 ncVar.getVar( strt , cnt , v_node_injection.data() );

 }  // end( NetworkBlockSolution::deserialize( NcGroup & , size_t ) )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::deserialize( const netCDF::NcGroup & group ,
		  std::vector< NetworkBlockSolution * > & sols , size_t idx )
{
 // get the type of all NetworkBlockSolution
 std::string tmp;
 auto gtype = group.getAtt( "NBSType" );
 if( gtype.isNull() )
  throw( std::invalid_argument( "NetworkBlockSolution::deserialize: NBSType "
				"not present" ) );
 gtype.getValues( tmp );

 // now deserialize them all
 for( auto & soli : sols ) {
  auto result = new_Solution( tmp );
  auto NSi = dynamic_cast< NetworkBlockSolution * >( result );
  if( ! NSi )
   throw( std::invalid_argument( "NetworkBlockSolution::deserialize: "
				 "invalid NetworkBlockSolution " +
				 std::to_string( idx ) ) );
  NSi->deserialize( group , idx++ );
  soli = NSi;
  }
 }  // end( NetworkBlockSolution::deserialize( netCDF::NcGroup & group ,
    //		           std::vector< NetworkBlockSolution * > , size_t ) )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::read( const Block * block )
{
 auto NB = dynamic_cast< const NetworkBlock * >( block );
 if( ! NB )
  throw( std::invalid_argument(
	       "NetworkBlockSolution::read: block is not a NetworkBlock" ) );

 f_number_nodes = NB->get_number_nodes();
 f_number_intervals = NB->get_number_intervals();

 if( ! v_node_injection.empty() ) {
  // read the node injection variables, or, at an interval whose balance
  // rows are in the father, the value of what they stand for [see
  // NetworkBlock::get_balance_constraint_coefficients()] - - - - - - - - -
  std::vector< NetworkBlock::InjectionTerm > terms;
  double h;
  for( Index t = 0 ; t < f_number_intervals ; ++t ) {
   if( auto NIt = NB->get_const_node_injection( t ) )
    for( Index i = 0 ; i < f_number_nodes ; ++i )
     v_node_injection[ t ][ i ] = NIt[ i ].get_value();
   else
    for( Index i = 0 ; i < f_number_nodes ; ++i ) {
     if( ! NB->get_balance_constraint_coefficients( t , i , false , terms ,
						     h ) )
      throw( std::logic_error( "NetworkBlockSolution::read: no node "
			       "injection and no balance in the father" ) );
     for( const auto & [ var , g ] : terms )
      h += g * var->get_value();
     v_node_injection[ t ][ i ] = h;
     }
   }
  }

 }  // end( NetworkBlockSolution::read )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::write( Block * block )
{
 auto NB = dynamic_cast< NetworkBlock * >( block );
 if( ! NB )
  throw( std::invalid_argument(
	      "NetworkBlockSolution::write: block is not a NetworkBlock" ) );

 if( f_number_nodes != NB->get_number_nodes() )
  throw( std::invalid_argument(
		  "NetworkBlockSolution::write: inconsistent node number" ) );

 if( f_number_intervals != NB->get_number_intervals() )
  throw( std::invalid_argument(
	      "NetworkBlockSolution::write: inconsistent instants number" ) );

 // with the balance rows in the father there is no node injection Variable
 // to write, its value being that of the other Variable
 if( ! v_node_injection.empty() )
  // write the node injection variables- - - - - - - - - - - - - - - - - - -
  for( Index t = 0 ; t < f_number_intervals ; ++t )
   if( auto NIt = NB->get_node_injection( t ) )
    for( Index i = 0 ; i < f_number_nodes ; ++i )
     NIt[ i ].set_value( v_node_injection[ t ][ i ] );

 }  // end( NetworkBlockSolution::write )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::serialize( netCDF::NcGroup & group ) const
{
 Solution::serialize( group );

 // "NumberNodes" is mandatory- - - - - - - - - - - - - - - - - - - - - - - -
 auto nn = group.addDim( "NumberNodes" , f_number_nodes );

 // "NumberInstants" is optional- - - - - - - - - - - - - - - - - - - - - - -
 netCDF::NcDim ni;
 if( f_number_intervals > 1 )
  ni = group.addDim( "NumberInstants" , f_number_intervals );

 // serialize the Node Injection- - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_node_injection.empty() ) {
  if( ni.isNull() ) {
   std::vector< double > tmp_injection( f_number_nodes );
   for( Index i = 0 ; i < f_number_nodes ; ++i )
    tmp_injection[ i ] = v_node_injection[ 0 ][ i ];
   ::serialize< double >( group , "NodeInjection" , netCDF::NcDouble() ,
                          nn , tmp_injection );
   }
  else
   ::serialize< double , 2 >( group , "NodeInjection" , netCDF::NcDouble() ,
                              { ni , nn } , v_node_injection );
  }
 }  // end( NetworkBlockSolution::serialize( NcGroup & ) )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::serialize( netCDF::NcGroup & group , size_t idx )
 const
{
 // "NumberNetworks" is mandatory, and it must be there already - - - - - - -
 auto nnw = group.getDim( "NumberNetworks" );
 if( nnw.isNull() )
  throw( std::invalid_argument(
	       "NetworkBlockSolution::serialize: missing NumberNetworks" ) );

 if( idx >= nnw.getSize() )
  throw( std::invalid_argument(
	                  "NetworkBlockSolution::serialize: invalid idx" ) );

 // "NumberNodes" is mandatory, and if it is not there already it must be
 // created right now - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 auto nn = group.getDim( "NumberNodes" );
 if( nn.isNull() ) {
  if( idx == 0 )  // first call, initialize it
   nn = group.addDim( "NumberNodes" , f_number_nodes );
  else
   throw( std::invalid_argument(
	          "NetworkBlockSolution::serialize: missing NumberNodes" ) );
  }

 size_t start = idx;
 // "TotalNumberInstants" is optional, but it must be there already - - - - -
 auto tni = group.getDim( "TotalNumberInstants" );
 if( tni.isNull() )
  tni = nnw;
 else {
  if( tni.getSize() < nnw.getSize() )
   throw( std::invalid_argument( "NetworkBlockSolution::serialize: less "
				 "instants than networks" ) );

  // if TotalNumberInstants > NumberNetworks, EndInstant is mandatory
  auto EI = group.getVar( "EndInstant" );
  if( EI.isNull() ) {  // if it's not there
   if( idx == 0 )      // and idx == 0, create it now
    EI = group.addVar( "EndInstant" , netCDF::NcInt() , { nnw } );
   else
    throw( std::invalid_argument( "NetworkBlockSolution::serialize: "
				  "missing EndInstant" ) );
   }

  // EndInstant is an NcInt, read in an int and not in the size_t start
  int si = 0;
  if( idx > 0 ) {
   std::vector< size_t > vidx = { idx - 1 };
   EI.getVar( vidx , & si );
   }
  start = si;

  // now write EndInstant[ idx ]
  std::vector< size_t > vidx = { idx };
  EI.putVar( vidx , static_cast< int >( start + f_number_intervals ) );
  }

 // now serialize the data structures - - - - - - - - - - - - - - - - - - - -

 if( ! v_node_injection.empty() ) {  // node injections have to be serialised
  netCDF::NcVar NI;  // NodeInjection

  if( idx == 0 )  // first call, have to initialize
   NI = group.addVar( "NodeInjection" , netCDF::NcDouble() , { tni , nn } );
  else            // subsequent cqll, read what is supposedly already there
   NI = group.getVar( "NodeInjection" );

  std::vector< size_t > strt = { start , 0 };
  std::vector< size_t > cnt = { f_number_intervals , f_number_nodes };
  NI.putVar( strt , cnt , v_node_injection.data() );
  }
 }  // end( NetworkBlockSolution::serialize( NcGroup & , size_t ) )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::serialize( netCDF::NcGroup & group ,
	    const std::vector< NetworkBlockSolution * > & sols , size_t idx )
{
 // the format has no way to say that a NetworkBlockSolution is absent: all
 // of them must be there, and the group is left untouched if one is not
 for( Index i = 0 ; i < sols.size() ; ++i )
  if( ! sols[ i ] )
   throw( std::invalid_argument( "NetworkBlockSolution::serialize: the "
				 "compressed format needs all the "
				 "NetworkBlockSolution, " + std::to_string( i )
				 + " is absent" ) );

 // ensure NumberNetworks is there
 auto nnw = group.getDim( "NumberNetworks" );
 if( nnw.isNull() )
  nnw = group.addDim( "NumberNetworks" , sols.size() );

 if( idx >= nnw.getSize() )
  throw( std::invalid_argument( "NetworkBlockSolution::serialize: invalid "
				"idx" ) );

 // ensure TotalNumberInstants is there, if needed
 Index ni = 0;
 for( auto nbsi : sols )
  ni += nbsi->get_number_intervals();

 if( ni < nnw.getSize() )
  throw( std::invalid_argument( "NetworkBlockSolution::serialize: less "
				"instants than networks" ) );

 auto tni = group.getDim( "TotalNumberInstants" );
 if( tni.isNull() && ( ni > nnw.getSize() ) )
  group.addDim( "TotalNumberInstants" , ni );

 // ensure type is there
 auto ty = group.getAtt( "NBSType" );
 if( ty.isNull() )
  group.putAtt( "NBSType" , (sols.front())->classname() );

 // finally, serialize all NetworkBlockSolution
 for( auto nbsi : sols )
  nbsi->serialize( group , idx++ );

 }  // end( NetworkBlockSolution::serialize( NcGroup & ,
    //                   std::vector< NetworkBlockSolution * > & , size_t ) )

/*--------------------------------------------------------------------------*/

NetworkBlockSolution * NetworkBlockSolution::scale( double factor ) const
{
 auto sol = clone();

 if( factor == 1 )
  return( sol );

 if( ! v_node_injection.empty() )
  for( Index t = 0 ; t < f_number_intervals ; ++t )
   for( Index i = 0 ; i < f_number_nodes ; ++i )
    sol->v_node_injection[ t ][ i ] *= factor;

 return( sol );

 }  // end( NetworkBlockSolution::scale )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::sum( const Solution * solution ,
				double multiplier )
{
 auto NBS = dynamic_cast< const NetworkBlockSolution * >( solution );
 if( ! NBS )
  throw( std::invalid_argument(
      "NetworkBlockSolution::sum: solution is not a NetworkBlockSolution" ) );

 if( f_number_nodes != NBS->f_number_nodes )
  throw( std::invalid_argument(
		    "NetworkBlockSolution::sum: inconsistent node number" ) );

 if( f_number_intervals != NBS->f_number_intervals )
  throw( std::invalid_argument(
	        "NetworkBlockSolution::sum: inconsistent instants number" ) );

 if( ! v_node_injection.empty() )
  for( Index t = 0 ; t < f_number_intervals ; ++t )
   for( Index i = 0 ; i < f_number_nodes ; ++i )
    v_node_injection[ t ][ i ] +=
                                NBS->v_node_injection[ t ][ i ] * multiplier;

 }  // end( NetworkBlockSolution::sum )

/*--------------------------------------------------------------------------*/

NetworkBlockSolution * NetworkBlockSolution::clone( bool empty ) const
{
 auto sol = new NetworkBlockSolution();

 if( ! empty )
  guts_of_clone( sol );

 return( sol );

 }  // end( NetworkBlockSolution::clone )

/*--------------------------------------------------------------------------*/

void NetworkBlockSolution::guts_of_clone( NetworkBlockSolution * sol ) const
{
 sol->f_number_nodes = f_number_nodes;
 sol->f_number_intervals = f_number_intervals;

 copy_multi_array( sol->v_node_injection , v_node_injection );

 }  // end( NetworkBlockSolution::clone )

/*--------------------------------------------------------------------------*/
/*--------------------- End File NetworkBlock.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
