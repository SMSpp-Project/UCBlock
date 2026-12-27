/*--------------------------------------------------------------------------*/
/*--------------------- File DCNetworkBlock.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the DCNetworkBlock class.
 *
 * \author Wim van Ackooij \n
 *         EDF R&D OSIRIS \n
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
 * \author Quentin Jacquet \n
 *         EDF R&D OSIRIS \n
 *
 * \copyright &copy; by Wim van Ackooij, Rafael Durbano Lobato,
 *                      Antonio Frangioni, Ali Ghezelsoflu, Quentin Jacquet
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <map>

#include <queue>

#include <utility>

#include "NetworkBlock.h"

#include "DCNetworkBlock.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "FRealObjective.h"

#include <Eigen/Sparse>

#include <Eigen/SparseLU>

#include <chrono>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

namespace
{

// kappa times a flow limit, an infinite limit staying infinite whatever
// kappa is (also 0, where the product would be NaN), as in BatteryUnitBlock
double kappa_bound( double kappa , double bound )
{
 return( std::isinf( bound ) ? bound : kappa * bound );
 }

}  // end( unnamed namespace )

using SpMat = Eigen::SparseMatrix< double >;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register DCNetworkBlock to the Block factory
SMSpp_insert_in_factory_cpp_1( DCNetworkBlock );

// register DCNetworkBlockSolution to the Solution factory
SMSpp_insert_in_factory_cpp_0( DCNetworkBlockSolution );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// register DCNetworkData to the NetworkData factory

using DCNetworkData = DCNetworkBlock::DCNetworkData;

SMSpp_insert_in_factory_cpp_0( DCNetworkData );

/*--------------------------------------------------------------------------*/
/*---------------------------- LOCAL FUNCTIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

// the nodes that have a nodal balance row of their own in the PTDF and CYCLE
// formulations (all of them if all is true): the ends of the HVDC lines and
// the reference nodes of the components of the DC lines that are not, but
// the first of them, whose balance the overall balance row closes; the rows
// of the DC lines imply the balance at every other node

static std::vector< bool > balance_row_nodes( DCNetworkData * nd , bool all )
{
 const auto number_nodes = nd->get_number_nodes();
 std::vector< bool > is_row( number_nodes , all );
 if( all )
  return( is_row );

 for( auto line_id : nd->get_HVDC_lines() ) {
  is_row[ nd->get_start_line()[ line_id ] ] = true;
  if( ! nd->is_hypergraph() )
   is_row[ nd->get_end_line()[ line_id ] ] = true;
  else
   for( auto e : nd->get_end_lines()[ line_id ] )
    is_row[ e ] = true;
  }

 if( nd->get_nb_connected_components() == 0 )
  nd->identify_connected_components();

 if( nd->get_nb_connected_components() > 1 ) {
  bool first = true;
  for( const auto & comp : nd->get_subgraphs() )
   if( ! is_row[ comp.front() ] ) {
    if( ! first )
     is_row[ comp.front() ] = true;
    first = false;
    }
  }

 return( is_row );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF DCNetworkData -------------------------*/
/*--------------------------------------------------------------------------*/

void DCNetworkData::deserialize( const netCDF::NcGroup & group )
{
 NetworkData::deserialize( group );

 if( ! deserialize_local_dim( group , "ReferenceNode" , f_reference_node ,
			      true ) )
  f_reference_node = 0;

 if( f_reference_node >= f_number_nodes )
  throw( std::invalid_argument( "DCNetworkData::deserialize: ReferenceNode "
				+ std::to_string( f_reference_node ) +
				" is not a node" ) );

 // Optional variables

 if( f_number_nodes == 1 )
  return;

 deserialize_local_dim( group , "NumberLines" , f_number_lines , false );

 if( ! deserialize_local_dim( group , "NumberBranches" , f_number_branches ,
			      true ) )
  f_number_branches = f_number_lines;

 Index time_instants = 1;
 deserialize_local_dim( group , "NumberInstants" , time_instants , true );
 
 ::deserialize( group , "StartLine" , f_number_branches , v_start_line ,
                false , false );

 ::deserialize( group , "EndLine" , f_number_branches , v_end_line ,
                false , false );

 for( Index i = 0 ; i < f_number_branches ; ++i ) {
  if( ( v_start_line[ i ] < 0 ) || ( v_start_line[ i ] >= f_number_nodes ) )
   throw( std::invalid_argument( "DCNetworkData::deserialize: "
				 "wrong start node number " +
				 std::to_string( v_start_line[ i ] ) ) );

  if( ( v_end_line[ i ] < 0 ) || ( v_end_line[ i ] >= f_number_nodes ) )
   throw( std::invalid_argument( "DCNetworkData::deserialize: "
				 "wrong end node number " +
				 std::to_string( v_end_line[ i ] ) ) );

  if( v_start_line[ i ] == v_end_line[ i ] )
   throw( std::invalid_argument( "DCNetworkData::deserialize: "
				 "start node == end node for branch " +
				 std::to_string( v_end_line[ i ] ) ) );
  }

 ::deserialize( group , "MaxPowerFlow" ,
		{ f_number_lines , time_instants } , v_max_power_flow , true ,
		true );

 ::deserialize( group , "MinPowerFlow" ,
		{ f_number_lines , time_instants } , v_min_power_flow , true ,
		true );

 if( ! ::deserialize( group , "Efficiency" ,
		      { f_number_branches ,
			time_instants } , v_efficiency , true , true ) ) {
  using index = boost::multi_array< double , 2 >::index;
  const std::vector< index > size = { f_number_branches , 1 };
  v_efficiency.resize( size );
  for( Index b = 0 ; b < f_number_branches ; ++b )
   v_efficiency[ b ][ 0 ] = 1;
  }

 ::deserialize( group , "NetworkCost" , f_number_lines , v_network_cost ,
                true , true );

 // a negative cost makes V_l >= | F_l | unbounded above in the objective
 for( Index l = 0 ; l < v_network_cost.size() ; ++l )
  if( v_network_cost[ l ] < 0 )
   throw( std::logic_error( "DCNetworkBlock::DCNetworkData::deserialize: "
                            "NetworkCost of line " + std::to_string( l ) +
                            " is negative, which makes the problem "
                            "unbounded" ) );

 ::deserialize( group , "LineSusceptance" , f_number_lines ,
		v_line_susceptance , true , true );

 if( v_line_susceptance.empty() )
  f_number_HVDC_lines = f_number_lines;
 else {
  f_number_HVDC_lines = std::count_if( v_line_susceptance.begin() ,
				       v_line_susceptance.end() ,
				       []( auto s ) { return( s == 0 ); }
				       );
  if( f_number_HVDC_lines == f_number_lines )
   v_line_susceptance.clear();
  }

 //!! TODO: in the hypergraph case the line names are garbled!!
 ::deserialize( group , "LineName" , f_number_lines , v_line_names );

 if( is_hypergraph() ) {
  std::vector< Index > id;
  ::deserialize( group , "HyperArcID" , f_number_branches , id ,
                 false , false );

  // < start node , end node , branch name >
  std::vector< std::vector< std::tuple< Index , Index , Index > > >
                                                      tmp( f_number_lines );
  for( Index i = 0 ; i < f_number_branches ; ++i ) {
   if( ( id[ i ] < 0 ) || ( id[ i ] >= f_number_lines ) )
    throw( std::invalid_argument( "DCNetworkData::deserialize: "
				  "wrong hyperarc id " +
				  std::to_string( id[ i ] ) ) );
   tmp[ id[ i ] ].push_back( std::make_tuple( v_start_line[ i ] ,
                                              v_end_line[ i ] , i ) );
   if( std::get< 0 >( tmp[ id[ i ] ].front() ) !=
       std::get< 0 >( tmp[ id[ i ] ].back() ) )
    throw( std::invalid_argument( "DCNetworkData::deserialize: "
				  "branches for line " +
				  std::to_string( id[ i ] ) +
				  " have different start" ) );
   }

  // sort all tmp[ i ] for increasing end node
  for( Index i = 0 ; i < f_number_lines ; ++i ) {
   if( tmp[ i ].empty() )
    throw( std::invalid_argument( "DCNetworkData::deserialize: "
				  "no branches for line " +
				  std::to_string( i ) ) );
   std::sort( tmp[ i ].begin() , tmp[ i ].end() ,
              []( auto & a , auto & b ) {
               return( std::get< 1 >( a ) < std::get< 1 >( b ) ); } );
   for( Index j = 1 ; j < tmp[ i ].size() ; ++j )
    if( std::get< 1 >( tmp[ i ][ j ] ) == std::get< 1 >( tmp[ i ][ j - 1 ] ) )
     throw( std::invalid_argument( "DCNetworkData::deserialize: "
				   "repeated end node for line " +
				   std::to_string( i ) ) );
   }

  // resize v_start_line and put there the right start nodes
  v_start_line.resize( f_number_lines );
  for( Index i = 0 ; i < f_number_lines ; ++i )
   v_start_line[ i ] = std::get< 0 >( tmp[ i ].front() );

  // clear v_end_line
  v_end_line.clear();

  // build v_end_lines and v_h_efficiency
  v_end_lines.resize( f_number_lines );
  time_instants = v_efficiency.shape()[ 1 ];
  v_h_efficiency.resize( time_instants );
  for( Index t = 0 ; t < time_instants ; ++t )
   v_h_efficiency[ t ].resize( f_number_lines );

  // a line with a nonzero susceptance obeys the voltage law between its
  // two ends, hence it has a single branch; a hyperarc is a controllable
  // flow, independent of the angles, whose susceptance must be zero
  if( ! v_line_susceptance.empty() )
   for( Index i = 0 ; i < f_number_lines ; ++i )
    if( ( v_line_susceptance[ i ] != 0 ) && ( tmp[ i ].size() > 1 ) )
     throw( std::invalid_argument( "DCNetworkData::deserialize: hyperarc " +
				   std::to_string( i ) + " has nonzero "
				   "susceptance" ) );

  for( Index i = 0 ; i < f_number_lines ; ++i ) {
   v_end_lines[ i ].resize( tmp[ i ].size() );
   for( Index j = 0 ; j < tmp[ i ].size() ; ++j )
    v_end_lines[ i ][ j ] = std::get< 1 >( tmp[ i ][ j ] );

   for( Index t = 0 ; t < time_instants ; ++t ) {
    v_h_efficiency[ t ][ i ].resize( tmp[ i ].size() );
    for( Index j = 0 ; j < tmp[ i ].size() ; ++j )
     v_h_efficiency[ t ][ i ][ j ] =
                        v_efficiency[ std::get< 2 >( tmp[ i ][ j ] ) ][ t ];
    }
   }

  // the formulations read the two ends of a line with a nonzero
  // susceptance in get_end_line(), which then holds the (first) end node
  // of every line; with no such line it stays empty
  if( ! v_line_susceptance.empty() ) {
   v_end_line.resize( f_number_lines );
   for( Index i = 0 ; i < f_number_lines ; ++i )
    v_end_line[ i ] = v_end_lines[ i ].front();
   }

  // clear v_efficiency
  using index = boost::multi_array< double , 2 >::index;
  const std::vector< index > empty = { 0 , 0 };
  v_efficiency.resize( empty );

  }  // end( if( is_hypergraph() ) )

 stored_B2 = SpMat( f_number_nodes - 1 , f_number_nodes - 1 );
 stored_B2_inv = SpMat( f_number_nodes - 1 , f_number_nodes - 1 );

 ::deserialize( group , "NodeName" , f_number_nodes , v_node_names );

 }  // end( DCNetworkData::deserialize )

/*--------------------------------------------------------------------------*/

std::vector< std::string > DCNetworkData::expected_dims( void ) const {
 static const std::vector< std::string > ed =
 { "NumberLines" , "NumberBranches" , "ReferenceNode" , "NumberInstants" ,
   "__Singleton__" };

 auto ret = NetworkData::expected_dims();
 ret.insert( ret.end() , ed.begin() , ed.end() );

 return( ret );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

std::vector< std::string > DCNetworkData::expected_vars( void ) const {
 static const std::vector< std::string > ev =
 { "StartLine" , "EndLine" , "HyperArcID" , "MinPowerFlow" , "MaxPowerFlow" ,
   "LineSusceptance" , "NetworkCost" , "LineName" , "Efficiency" };

 auto ret = NetworkData::expected_vars();
 ret.insert( ret.end() , ev.begin() , ev.end() );

 return( ret );
 }

/*--------------------------------------------------------------------------*/

int DCNetworkData::get_reducedIdx( int idx ) const {
 if( nb_components == 1 ) {
  const int ref = get_reference_node();
  if( idx == ref )
   return( -1 );
  return( idx > ref ? idx - 1 : idx );
  }
 return( v_reduced_idx[ idx ] );
 }

/*--------------------------------------------------------------------------*/

int DCNetworkData::get_originalIdx( int idx ) const {
 if( nb_components == 1 ) {
  const int ref = get_reference_node();
  return( idx >= ref ? idx + 1 : idx );
  }
 // In the multi-component case, we use the explicit inverse mapping
 // v_original_idx[red_idx] = original_node
 return( v_original_idx[ idx ] );
 }

/*--------------------------------------------------------------------------*/

void DCNetworkData::identify_connected_components( void )
{
 Index nb_nodes = get_number_nodes();
 const auto & DC_lines = get_DC_lines();
 const auto & start_line = get_start_line();
 const auto & end_line = get_end_line();
 std::vector< std::vector< Index > > adj( nb_nodes );

 for( auto line_id : DC_lines ) {
  Index i = start_line[ line_id ];
  Index j = end_line[ line_id ];
  adj[ i ].push_back( j );
  adj[ j ].push_back( i );
 }
 v_component.assign( nb_nodes , -1 );
 nb_components = 0;

 for( Index v = 0 ; v < nb_nodes ; ++v ) {
  if( v_component[ v ] != -1 ) continue;

  std::queue< Index > q;
  q.push( v );
  v_component[ v ] = nb_components;

  while( ! q.empty() ) {
   Index u = q.front();
   q.pop();
   for( Index w : adj[ u ] ) {
    if( v_component[ w ] == -1 ) {
     v_component[ w ] = nb_components;
     q.push( w );
    }
   }
  }

  ++nb_components;
 }

 // Now simply identify each collection of nodes
 v_nodes_in_component.resize( nb_components );
 for( Index v = 0 ; v < nb_nodes ; ++v )
  v_nodes_in_component[ v_component[ v ] ].push_back( v );
 }

/*--------------------------------------------------------------------------*/

void DCNetworkData::compute_DCDF( c_Subset & HVDC_lines ,
                                  const SpMat & PTDF_matrix , Index time ,
                                  double tikhonov_coeff )
{
 const auto number_nodes = get_number_nodes();
 const auto number_lines = get_number_lines();
 const auto & start_line = get_start_line();
 const auto & end_line = get_end_line();
 
 // Connected components must already be known
 const size_t nb_c = get_nb_connected_components();

 // linking constraints between DC and HVDC
 SpMat A_DC_transpose( number_nodes - nb_c , number_lines );
 double eta = 1.0;
 for( auto & line_id : HVDC_lines ) {
  // Start node contribution (+1)
  Index s = start_line[ line_id ];
  int rs = get_reducedIdx( s );
  if( rs >= 0 )
   A_DC_transpose.coeffRef( rs , line_id ) = 1.0;
  if( ! is_hypergraph() ) { // no hypergraph
   eta = get_line_efficiency( line_id , time );
   // efficiency of the HVDC line
   Index e = end_line[ line_id ];
   int re = get_reducedIdx( e );
   if( re >= 0 )
    A_DC_transpose.coeffRef( re , line_id ) = -eta;
   }
  else { // with hypergraph
   for( Index i = 0 ; i < get_end_lines()[ line_id ].size() ; ++i ) {
    eta = get_line_efficiencies( line_id , time )[ i ];
    // efficiency of the hyperarc
    Index e = get_end_lines()[ line_id ][ i ];
    int re = get_reducedIdx( e );
    if( re >= 0 )
     A_DC_transpose.coeffRef( re , line_id ) = -eta;
    }
   }
  }
 DCDF = -PTDF_matrix * A_DC_transpose;
 DCDF_was_computed = time;
 DCDF_tikhonov_coeff = tikhonov_coeff;
 DCDF_computed = true;
 }

/*--------------------------------------------------------------------------*/

SpMat DCNetworkData::get_PTDF( c_Subset & DC_lines , double tikhonov_coeff )
{
 // get data
 const auto number_nodes = get_number_nodes();
 const auto number_lines = get_number_lines();
 const auto & start_line = get_start_line();
 const auto & end_line = get_end_line();

 // Compute any connected components now 
 // If the number of components is not initialized, do the computation.
 // Otherwise rely on what is stored
 if ( get_nb_connected_components() == 0 )
  identify_connected_components();

 // update nb_c if need be
 const size_t nb_c = get_nb_connected_components();
 const auto & v_comp = get_subgraphs();

 // with no line with nonzero susceptance every node is a reference and
 // the matrix has no column
 if( nb_c >= number_nodes )
  return( SpMat( number_lines , 0 ) );

 /*-- some possible printing for debugging if need be
  std::cout << " Found " << nb_c << " connected components\n";
 for( int i = 0 ; i < nb_c ; ++i ) {
  std::cout << " Component " << i << " has nodes = ";
  for( int j = 0 ; j < v_comp[ i ].size() ; ++j )
   std::cout << v_comp[ i ][ j ] << " ; ";
  std::cout << "\n";
 } */

 // construct the matrix using two sub-matrices B_bar and B_hat
 // note that v_line_susceptance may be empty but it is only used inside
 // the for( ... : DC_lines ), which do not execute if it is
 SpMat B_hat = SpMat( number_lines , number_nodes );
 for( auto line_id : DC_lines ) {
  auto s = v_line_susceptance[ line_id ];
  B_hat.insert( line_id , start_line[ line_id ] ) = s;
  B_hat.insert( line_id , end_line[ line_id ] ) = - s;
  }

 // two nodes can be joined by more than one line, and then the susceptances
 // of all of them add up in the same entry: the entries are therefore summed
 // into, insert() being only for one that is not there yet
 SpMat B_bar = SpMat( number_nodes , number_nodes );
 std::vector< double > B_bar_diag( number_nodes , 0.0 );
 for( auto line_id : DC_lines ) {
  auto s = v_line_susceptance[ line_id ];
  B_bar.coeffRef( start_line[ line_id ] , end_line[ line_id ] ) -= s;
  B_bar.coeffRef( end_line[ line_id ] , start_line[ line_id ] ) -= s;
  B_bar_diag[ start_line[ line_id ] ] += s;
  B_bar_diag[ end_line[ line_id ] ] += s;
  }

 for( Index node_id = 0 ; node_id < number_nodes ; ++node_id )
  B_bar.coeffRef( node_id , node_id ) += B_bar_diag[ node_id ] +
                                         tikhonov_coeff;

 /*
 * When only a single connected component is there, the situation is simple
 *  we pick the reference node and form the Identity matrix from which we
 *  delete that row
 * When multiple connected components are there, potentially just having a
 * single node altogether (isolated node)
 *  then the situation consists of picking a reference node per "AC block"
 *  this too is fairly simple and consists of deleting as many rows as need be 
 *  in fact one per connected component
 * In the latter case we will not (at least for the time being) allow the user
 * to pick a reference node per component
 *  and will do this for him. 
 * Should we opt to remove this freedom from the user alltogether then the code
 * can be simplified
 */ 
 SpMat I_nref = SpMat( number_nodes , number_nodes - nb_c );
 if( nb_c == 1 ) {
  Index ref_node = get_reference_node();
  for( Index node_id = 0 ; node_id < ref_node ; ++node_id )
    I_nref.insert( node_id , node_id ) = 1.;
  for( Index node_id = ref_node ; node_id < number_nodes - 1 ; ++node_id )
    I_nref.insert( node_id + 1 , node_id ) = 1.;
 }
 else {
  // Identification of the reference nodes
  v_reduced_idx.resize( number_nodes , -1 );
  v_original_idx.resize( number_nodes - nb_c , -1 );
  std::vector< bool > is_ref( number_nodes , false );
  for( const auto & comp : v_comp )
   is_ref[ comp.front() ] = true;

  int col = 0;
  for( Index node_id = 0 ; node_id < number_nodes ; ++node_id ) {
   if( ! is_ref[ node_id ] ) {
    I_nref.insert( node_id , col ) = 1.0;
    v_reduced_idx[ node_id ] = col;
    v_original_idx[ col ] = node_id;
    ++col;
   }
  }
 }
 I_nref.makeCompressed();

 // construction of B1 and B2 (see documentation)
 SpMat B1 = B_hat * I_nref;
 SpMat B2 = I_nref.transpose() * B_bar * I_nref;

 // compute inverse of B2 and deduce PTDF
 SpMat PTDF_matrix;
 SpMat B2_inv = SpMat( number_nodes - nb_c , number_nodes - nb_c );
 std::pair< SpMat , SpMat > t = get_stored_B2();
 if( (t.first.rows() == number_nodes - nb_c) && B2.isApprox( t.first ) )
  B2_inv = t.second;
 else {
  // Inversion of sparse matrix with eigen (solve B2*X = I)
  //Eigen::BiCGSTAB<SpMat> solver;
  Eigen::SparseLU< SpMat > solver;
  solver.compute( B2 );
  SpMat I( number_nodes - nb_c , number_nodes - nb_c );
  I.setIdentity();
  if( solver.info() != Eigen::Success )
   throw( std::logic_error( "DCNetworkData::get_PTDF: the reduced "
                            "susceptance matrix cannot be factorised" ) );
  else {
   B2_inv = solver.solve( I );
   set_stored_B2( B2 , B2_inv );
   }
  }

 PTDF_matrix = B1 * B2_inv;

 return( PTDF_matrix );
 }

/*--------------------------------------------------------------------------*/


void DCNetworkData::compute_cycle_basis( void ) {
 if( cycle_basis_was_computed )
  return;

 const Index number_nodes = get_number_nodes();

 const auto & start_line = get_start_line();
 const auto & end_line = get_end_line();
 const auto & DC_lines = get_DC_lines();

 v_cycle_basis.clear();
 v_line_cycles.clear();

 // the DC lines at each node, with the node at their other end; a DC line
 // from a node to itself is a cycle of its own
 std::vector< std::vector< std::pair< Index , Index > > > adj( number_nodes );
 for( Index line_id : DC_lines ) {
  const Index u = start_line[ line_id ];
  const Index v = end_line[ line_id ];
  if( u == v ) {
   v_cycle_basis.push_back( { u , u } );
   v_line_cycles.push_back( { { line_id , +1 } } );
   continue;
   }
  adj[ u ].emplace_back( v , line_id );
  adj[ v ].emplace_back( u , line_id );
  }

 // a spanning forest of the DC lines, one tree per connected component,
 // each node recording its parent and the line joining it to the parent
 m_spanning_parent.assign( number_nodes , -1 );
 m_spanning_line.assign( number_nodes , -1 );
 std::vector< Index > depth( number_nodes , 0 );
 std::vector< Index > stack;

 for( Index root = 0 ; root < number_nodes ; ++root ) {
  if( ( m_spanning_parent[ root ] != -1 ) || adj[ root ].empty() )
   continue;

  m_spanning_parent[ root ] = int( root );
  stack.push_back( root );
  while( ! stack.empty() ) {
   const Index u = stack.back();
   stack.pop_back();
   for( const auto & [ v , line_id ] : adj[ u ] )
    if( m_spanning_parent[ v ] == -1 ) {
     m_spanning_parent[ v ] = int( u );
     m_spanning_line[ v ] = int( line_id );
     depth[ v ] = depth[ u ] + 1;
     stack.push_back( v );
     }
   }
  }

 // the fundamental cycle of each DC line out of the forest: the line from
 // its start node u to its end node v, then the path in the forest from v
 // back to u, going up from v to the common ancestor and down to u
 for( Index line_id : DC_lines ) {
  const Index u = start_line[ line_id ];
  const Index v = end_line[ line_id ];
  if( ( u == v ) || ( m_spanning_line[ u ] == int( line_id ) ) ||
      ( m_spanning_line[ v ] == int( line_id ) ) )
   continue;

  std::map< Index , int > cycle = { { line_id , +1 } };
  Subset up = { u , v };  // the nodes from u to v, then up from v
  Subset down;            // the nodes up from u, to be reversed

  Index a = v;
  Index b = u;
  while( a != b ) {
   if( depth[ a ] >= depth[ b ] ) {  // a goes up, along the cycle
    const Index l = m_spanning_line[ a ];
    const Index p = m_spanning_parent[ a ];
    cycle[ l ] += ( start_line[ l ] == a ) ? +1 : -1;
    up.push_back( p );
    a = p;
    }
   else {                            // b goes up, against the cycle
    const Index l = m_spanning_line[ b ];
    const Index p = m_spanning_parent[ b ];
    cycle[ l ] += ( start_line[ l ] == p ) ? +1 : -1;
    down.push_back( b );
    b = p;
    }
   }

  // the node cycle u, v, ..., common ancestor, ..., u
  up.insert( up.end() , down.rbegin() , down.rend() );
  v_cycle_basis.push_back( std::move( up ) );
  v_line_cycles.push_back( std::move( cycle ) );
  }

 cycle_basis_was_computed = true;
}

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF DCNetworkBlock ------------------------*/
/*--------------------------------------------------------------------------*/

DCNetworkBlock::~DCNetworkBlock()
{
 Constraint::clear( v_power_flow_injection_const );
 Constraint::clear( v_DC_HVDC_power_flow_const );
 Constraint::clear( v_power_flow_relax_abs );
 Constraint::clear( v_power_flow_def);
 Constraint::clear( v_power_flow_limit_const );
 Constraint::clear( v_power_flow_limit_design_const );
 Constraint::clear( v_power_flow_limit_design_min_const );
 overall_balanced_const.clear();
 Constraint::clear( v_CYCLE_def_flow_const );
 Constraint::clear( v_CYCLE_def_cycle_const );
 Constraint::clear( v_KIRCHHOFF_power_flow_def );
 Constraint::clear( v_KIRCHHOFF_node_balance_const );
 Constraint::clear( v_reference_angle_const );

 objective.clear();

 // delete the DCNetworkData if it is local
 if( f_local_NetworkData )
  delete( f_NetworkData );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void DCNetworkBlock::deserialize( const netCDF::NcGroup & group )
{
 // deal with the DCNetworkData first

 Index NumberNodes;
 if( deserialize_local_dim( group , "NumberNodes" , NumberNodes ) ) {
  // since the dimension "NumberNodes" has been provided, a DCNetworkData
  // is there: deserialize is and mark it as being local
  if( f_local_NetworkData ) {   // if the NetworkData has not been passed
   delete( f_NetworkData );     // from UCBlock, then delete it
   f_NetworkData = nullptr;
   }
  auto DCND = get_new_NetworkData();
  DCND->deserialize( group );
  if( f_NetworkData &&
      ( f_NetworkData->get_number_nodes() != DCND->get_number_nodes() ) )
   throw( std::logic_error(
     "DCNetworkBlock::deserialize: NumberNodes "
     "not matching between NetworkData" ) );
  f_NetworkData = DCND;
  f_local_NetworkData = true;
  // a [DC]NetworkData has been provided, so the size of the given vector
  // of active demand must be equal to the number of nodes.
  ::deserialize( group , "ActiveDemand" , NumberNodes , v_ActiveDemand );
  }
 else {
  // a DCNetworkData has not been provided, but the active demand may still
  // have been provided

  auto ActiveDemand = group.getVar( "ActiveDemand" );

  if( ! ActiveDemand.isNull() ) {
   // the active demand has indeed been provided.

   if( ActiveDemand.getDimCount() != 1 )
    // the active demand must be a one-dimensional array
    throw( std::invalid_argument(
     "DCNetworkBlock::deserialize(): ActiveDemand should have one dimension, "
     "but it has " + std::to_string( ActiveDemand.getDimCount() ) ) );

   // retrieve the number of nodes from the size of the given netCDF variable
   NumberNodes = ActiveDemand.getDim( 0 ).getSize();

   // resize the vector of active demand.
   v_ActiveDemand.resize( NumberNodes );

   // retrieve the active demand from the netCDF variable.
   ActiveDemand.getVar( v_ActiveDemand.data() );
   }
  }

 // the constants of the lines, all 1 if not given [see set_kappa()]
 ::deserialize( group , "Kappa" , get_number_lines() , v_kappa );

 // note: NetworkBlock::deserialize() is called after dealing with the
 //       DCNetworkData, so that it's there when the list of expected stuff
 //       is constructed and checked
 NetworkBlock::deserialize( group );

 }  // end( DCNetworkBlock::deserialize )

/*--------------------------------------------------------------------------*/

std::vector< std::string > DCNetworkBlock::expected_vars( void ) const {
 auto ret = NetworkBlock::expected_vars();
 ret.push_back( "ActiveDemand" );
 ret.push_back( "Kappa" );

 return( ret );
 }

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_abstract_variables( Configuration * stvv )
{
 if( variables_generated() )  // variables have already been generated
  return;                     // nothing to do

 // read Configuration to set the formulation
 Index wf = 2;  // 0: PTDF, 1: cycle, 2: Kirchhoff (default)
 if( ( ! stvv ) && f_BlockConfig )
  stvv = f_BlockConfig->f_static_variables_Configuration;
 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( stvv ) )
  wf = sci->f_value;

 // the father can write the rows of the node injections only if each of
 // them enters one row [see set_balance_in_father()]
 f_balance_in_father = f_balance_asked && ( get_number_nodes() > 1 ) &&
                       balance_allowed( wf );

 // call the method of the base class to generate node injection variables
 NetworkBlock::generate_abstract_variables( stvv );

 // flow and (if necessary) auxiliary cost variables are always there
 generate_PTDF_variables();
 
 switch( wf ) {
  case( 1 ): ftype = CYCLE;     generate_CYCLE_variables(); break;
  case( 2 ): ftype = KIRCHHOFF; generate_KIRCHHOFF_variables(); break;
  default:   ftype = PTDF; 
  }  

 set_variables_generated();

 }  // end( DCNetworkBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_PTDF_variables( void )
{
 /** This formulation corresponds to the "PTDF + FLOW" formulation of
  * "Linear Optimal Power Flow Using Cycle Flows" of
  *  Jonas Horsch, Henrik Ronellenfitsch, Dirk Witthaut, Tom Brown */

 auto number_lines = get_number_lines();
 if( number_lines <= 0 )
  return;

 // the power flow Variable
 v_power_flow.resize( number_lines );
 for( auto & var : v_power_flow )
  var.set_type( ColVariable::kContinuous );
 add_static_variable( v_power_flow , "p_flow_network" );

 if( has_network_cost() ) {
  // the auxiliary Variable V_l >= | F_l |, only where the flow can be
  // negative and the line has a cost: elsewhere | F_l | = F_l and the cost
  // sits on F_l itself, or there is none
  Index two_way = 0;
  for( Index l = 0 ; l < number_lines ; ++l )
   if( has_auxiliary_variable( l ) )
    ++two_way;
  v_auxiliary_variable.resize( two_way );
  for( auto & var : v_auxiliary_variable )
   var.set_type( ColVariable::kContinuous );
  add_static_variable( v_auxiliary_variable , "aux_network" );
  }
 }  // end( DCNetworkBlock::generate_PTDF_variables )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_CYCLE_variables( void )
{
 /** Implementation of "Linear Optimal Power Flow Using Cycle Flows" of
  *    Jonas Horsch, Henrik Ronellenfitsch, Dirk Witthaut, Tom Brown
  *
  * Here, we opt for the "CYCLE + FLOW" formulation with
  *   - variables "v_power_flow" as in the PTDF formulation (f_l in the paper)
  *   - variables "v_cycle_flow" (h_c in the paper) */

 const auto number_nodes = get_number_nodes();
 if( number_nodes <= 1 )
  return;

 const auto number_lines = get_number_lines();
 if( number_lines <= 0 )
  return;
  
 // the power flow variable on cycle basis
 // we know the number of cycles by the graph theory, see the paper.
 // So, no reason to call get_lines_in_cycle()
 v_cycle_flow.resize( f_NetworkData->get_lines_in_cycles().size() );

 for( auto & var : v_cycle_flow )
  var.set_type( ColVariable::kContinuous );
 add_static_variable( v_cycle_flow , "cycle_flow_network" );

 }  // end( DCNetworkBlock::generate_CYCLE_variables )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_KIRCHHOFF_variables( void )
{
 /** The Kirchhoff formulation uses:
  *  - power flow variables F_l for each line (same as PTDF / CYCLE)
  *  - voltage angle variables theta_n for each node that is an end of a
  *    line with nonzero susceptance (new)
  *
  * For pure HVDC networks (all susceptances zero), no angle variables are
  * needed since the flows are fully controllable. */

 const auto number_nodes = get_number_nodes();
 if( number_nodes <= 1 )
  return;

 // voltage angle variables are needed only if there are DC lines, and only
 // by the nodes that are an end of one
 if( ! f_NetworkData->is_HVDC() ) {
  const auto & start_line = f_NetworkData->get_start_line();
  const auto & end_line = f_NetworkData->get_end_line();
  v_voltage_angle_index.assign( number_nodes , Inf< Index >() );
  for( auto l : f_NetworkData->get_DC_lines() )
   v_voltage_angle_index[ start_line[ l ] ] =
     v_voltage_angle_index[ end_line[ l ] ] = 0;  // marked

  Index na = 0;
  for( auto & i : v_voltage_angle_index )
   if( i != Inf< Index >() )
    i = na++;

  v_voltage_angle.resize( na );
  for( auto & var : v_voltage_angle )
   var.set_type( ColVariable::kContinuous );
  add_static_variable( v_voltage_angle , "voltage_angle" );
  }
 }  // end( DCNetworkBlock::generate_KIRCHHOFF_variables )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_abstract_constraints( Configuration * stcc )
{
 if( constraints_generated() )  // constraints have already been generated
  return;                       // nothing to do

 if( ( ! stcc ) && f_BlockConfig )
  stcc = f_BlockConfig->f_static_constraints_Configuration;

 f_C_v_scal = 1;
 f_tikhonov_coeff = 0;
 f_ptdf_round = 1e-16; // Default value doing nothing

 if( auto SCdd = dynamic_cast< SimpleConfiguration< double > * >( stcc ) )
  f_C_v_scal = SCdd->f_value;
 else
  if( auto SCdd = dynamic_cast< SimpleConfiguration< std::pair< double ,
                                                                double > >
                                                     * >( stcc ) ) {
   f_C_v_scal = SCdd->f_value.first;
   f_tikhonov_coeff = SCdd->f_value.second;
   }
  else
   if( auto SCdd = dynamic_cast< SimpleConfiguration< std::vector< double > >
                                                      * >( stcc ) ) {
    if( SCdd->f_value.size() > 0 )
      f_C_v_scal = SCdd->f_value[ 0 ];
    if( SCdd->f_value.size() > 1 )
      f_tikhonov_coeff = SCdd->f_value[ 1 ];
    if( SCdd->f_value.size() > 2 )
      f_ptdf_round = SCdd->f_value[ 2 ];
   }

 switch( ftype ) {
  case( PTDF ):      generate_PTDF_constraints( stcc ); break;
  case( CYCLE ):     generate_CYCLE_constraints( stcc ); break;
  case( KIRCHHOFF ): generate_KIRCHHOFF_constraints( stcc ); break;
  default :
   throw( std::logic_error(
     "DCNetworkBlock::generate_abstract_constraints: "
     "unknown formulation type" ) );
  }

 // generate common constraints: bounds and cost (if there)
 generate_bound_constraints();         // generate flow limits
 generate_network_cost_constraints();  // generate cost constraints

 set_constraints_generated();

 }  // end( DCNetworkBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_CYCLE_constraints( Configuration * stcc ) {
 /** Implementation of "Linear Optimal Power Flow Using Cycle Flows" of
  *  Jonas Horsch, Henrik Ronellenfitsch, Dirk Witthaut, Tom Brown */

 const auto number_nodes = get_number_nodes();
 if( number_nodes <= 1 )
  return;

 // ----- First step: compute the cycle basis and spanning tree
 // cycle incidence matrices C_{lc} in the paper
 auto basis = f_NetworkData->get_lines_in_cycles();

 auto lines_in_tree = f_NetworkData->get_lines_in_spanning_tree();
 const auto & parent = f_NetworkData->get_spanning_parent();
 // Construct the children from the tree
 std::vector< std::vector< Index > > tree_children( number_nodes );
 for( Index i = 0 ; i < number_nodes ; ++i ) {
  int p = parent[ i ];
  if( p >= 0 && p != static_cast< int >( i ) ) {
   tree_children[ p ].push_back( i );
  }
 }

 /* eq (25): for all lines l,  f_l = sum_i T_{li} p_i  +  sum_c C_{lc} h_c */
 const auto & start_line = f_NetworkData->get_start_line();
 const auto & end_line = f_NetworkData->get_end_line();

 /*--------------------------------------------------------------------------*/
 /* build constraints f_l = Σ_i T_{li} p_i + Σ_c C_{lc} h_c                  */
 /*--------------------------------------------------------------------------*/
 auto & DC_lines = f_NetworkData->get_DC_lines();
 auto & HVDC_lines = f_NetworkData->get_HVDC_lines();
 int nb_dc_lines = DC_lines.size();

 v_CYCLE_def_flow_const.resize( nb_dc_lines );

 int id_dc_line = 0;
 for( auto & line_id : DC_lines ) {
  auto lfunc = new LinearFunction();

  /* -f_l term */
  double constant_term = 0.;
  lfunc->add_variable( &v_power_flow[ line_id ] , -1.0 );

  /* Σ_i T_{li} p_i : only if l is a tree edge */
  if( lines_in_tree.contains( line_id ) ) {
   int sign = -lines_in_tree[ line_id ];
   // be careful, path FROM node TO root, i.e, in the reverse contrary to the
   // spanning tree endpoints of the DC tree edge
   Index u = start_line[ line_id ];
   Index v = end_line[ line_id ];

   const Index number_nodes = get_number_nodes();
   std::vector< bool > in_S( number_nodes , false );
   // identify the child subtree S_l
   Index child;
   if( parent[ v ] == static_cast< int >( u ) )
    child = v;
   else if( parent[ u ] == static_cast< int >( v ) )
    child = u;
   else {
#ifndef NDEBUG
    assert(
     false && "Tree edge orientation inconsistent with spanning parent" );
#endif
   }

   std::queue< Index > q;
   q.push( child );
   in_S[ child ] = true;

   while( ! q.empty() ) {
    Index x = q.front();
    q.pop();
    for( Index c : tree_children[ x ] ) {
     in_S[ c ] = true;
     q.push( c );
    }
   }

   for( Index i = 0 ; i < number_nodes ; ++i ) {
    if( ! in_S[ i ] )
     continue;

    /* ---- expand p_i ---- */
    // nodal injection variable
    lfunc->add_variable( &v_node_injection[ 0 ][ i ] , sign );
    constant_term += sign * v_ActiveDemand[ i ];
   }

   /* HVDC contributions: as in the nodal balance, the flow leaves its
    * start node and reaches each end node times the efficiency, so that
    * the subtree loses f if it holds the start node and gains eta f for
    * each end node it holds; a line with all its nodes in the subtree
    * thus counts its losses (eta - 1) f, and one with none counts 0 */
   const bool hyper = f_NetworkData->is_hypergraph();
   for( auto hvdc_line : HVDC_lines ) {
    double coeff = in_S[ start_line[ hvdc_line ] ] ? -1.0 : 0.0;
    if( ! hyper ) {
     if( in_S[ end_line[ hvdc_line ] ] )
      coeff += get_line_efficiency( hvdc_line );
     }
    else {
     const auto & ends = f_NetworkData->get_end_lines()[ hvdc_line ];
     const auto & etas = get_line_efficiencies( hvdc_line );
     for( Index i = 0 ; i < ends.size() ; ++i )
      if( in_S[ ends[ i ] ] )
       coeff += etas[ i ];
     }

    if( coeff != 0 )
     lfunc->add_variable( &v_power_flow[ hvdc_line ] , coeff * sign );
   }
  }

  /* Σ_c C_{lc} h_c term */
  for( int cycle_id = 0 ; cycle_id < ( int )basis.size() ; ++cycle_id ) {
   const auto & cycle = basis[ cycle_id ];
   auto it = cycle.find( line_id );
   if( it != cycle.end() ) {
    lfunc->add_variable( &v_cycle_flow[ cycle_id ] , it->second );
   }
  }

  v_CYCLE_def_flow_const[ id_dc_line ].set_both( constant_term );
  v_CYCLE_def_flow_const[ id_dc_line ].set_function( lfunc );
  ++id_dc_line;
 }
 if( nb_dc_lines > 0 )
  add_static_constraint( v_CYCLE_def_flow_const , "v_CYCLE_def_flow_const" );

 // eq (25): forall cycle c, sum_l C_{lc}x_lf_l = 0
 if( basis.size() > 0 ) {
  v_CYCLE_def_cycle_const.resize( basis.size() );
  for( size_t cycle_id = 0 ; cycle_id < basis.size() ; ++cycle_id ) {
   auto lfunc = new LinearFunction();
   const auto & cycle = basis[ cycle_id ];
   for( const auto & [ line_id , coeff ] : cycle ) {
    lfunc->add_variable( &v_power_flow[ line_id ] ,
                         coeff / get_line_susceptance( line_id ) );
   }

   v_CYCLE_def_cycle_const[ cycle_id ].set_both( 0.0 );
   v_CYCLE_def_cycle_const[ cycle_id ].set_function( lfunc );
  }
  add_static_constraint( v_CYCLE_def_cycle_const , "v_CYCLE_def_cycle_const" );
 }

 // eq (25): sum_i p_i = 0, less the losses of the HVDC lines
 double constant_term = 0.;
 auto lfunc = overall_balance_function( constant_term );
 overall_balanced_const.set_function( lfunc );
 overall_balanced_const.set_lhs( constant_term );
 overall_balanced_const.set_rhs( constant_term );
 add_static_constraint( overall_balanced_const , "overall_balanced_const" );

 // Add the HVDC constraints for the cycle formulation

 // the nodal balances at the ends of the HVDC lines and at the references
 // of the components that the overall balance does not close
 generate_HVDC_nodal_constraints();

 /* --- old stuff
 auto & HVDC_lines = f_NetworkData->get_HVDC_lines();
 int nb_hvdc_lines = HVDC_lines.size();

 v_CYCLE_def_HVDC_const.resize( 2 * nb_hvdc_lines );
 int i_hvdc_line = 0;
 for( auto & hvdc_l : HVDC_lines ) {
   auto lfunc_1 = new LinearFunction();
   lfunc_1->add_variable( &v_node_injection[ 0 ][ start_line[ hvdc_l ] ],
			  -1.0 );
   lfunc_1->add_variable( &v_power_flow[ hvdc_l ], 1.0 );
   v_CYCLE_def_HVDC_const[ i_hvdc_line ].set_function( lfunc_1 );
   v_CYCLE_def_HVDC_const[ i_hvdc_line ].set_both(
				     -v_ActiveDemand[ start_line[ hvdc_l ] ] );

   auto lfunc_2 = new LinearFunction();
   lfunc_2->add_variable( &v_node_injection[ 0 ][ end_line[ hvdc_l ] ], -1.0 );
   lfunc_2->add_variable( &v_power_flow[ hvdc_l ], -1.0 );
   v_CYCLE_def_HVDC_const[ nb_hvdc_lines + i_hvdc_line ].set_function(
								     lfunc_2 );
   v_CYCLE_def_HVDC_const[ nb_hvdc_lines + i_hvdc_line ].set_both(
				       -v_ActiveDemand[ end_line[ hvdc_l ] ] );

   ++i_hvdc_line;
 }
 add_static_constraint( v_CYCLE_def_HVDC_const , "v_CYCLE_def_HVDC_const" );
 */
} // end( DCNetworkBlock::generate_CYCLE_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_KIRCHHOFF_constraints( Configuration * stcc )
{
 /** The Kirchhoff formulation directly encodes:
  *
  *  1. Kirchhoff's Voltage Law (KVL) for DC lines:
  *     F_l - B_l * ( theta_{from(l)} - theta_{to(l)} ) = 0
  *
  *  2. Kirchhoff's Current Law (KCL) at every node:
  *     -S_n + sum_{l: start(l)=n} F_l - sum_{l: end(l)=n} eta_l F_l = -D_n
  *
  *  3. Reference node angle fixed to zero:
  *     theta_{ref} = 0
  *
  * For pure HVDC networks (all susceptances zero), no angle variables
  * exist, and only the KCL node balance and flow limits are generated. */

 const auto number_nodes = get_number_nodes();
 if( number_nodes <= 1 )
  return;

 LinearFunction::v_coeff_pair vars;

 const auto & start_line = f_NetworkData->get_start_line();
 const auto & end_line = f_NetworkData->get_end_line();

 // --- KVL: flow-angle definition for DC lines ---
 // F_l - B_l * theta_{from(l)} + B_l * theta_{to(l)} = 0
 if( ! f_NetworkData->is_HVDC() ) {
  auto & DC_lines = f_NetworkData->get_DC_lines();
  v_KIRCHHOFF_power_flow_def.resize( DC_lines.size() );

  Index idx = 0;
  for( auto & line_id : DC_lines ) {
   double B_l = get_line_susceptance( line_id );
   vars.emplace_back( & v_power_flow[ line_id ] , 1.0 );
   vars.emplace_back( get_voltage_angle( start_line[ line_id ] ) , -B_l );
   vars.emplace_back( get_voltage_angle( end_line[ line_id ] ) , B_l );

   v_KIRCHHOFF_power_flow_def[ idx ].set_both( 0.0 );
   v_KIRCHHOFF_power_flow_def[ idx ].set_function(
                                    new LinearFunction( std::move( vars ) ) );
   ++idx;
   }

  add_static_constraint( v_KIRCHHOFF_power_flow_def ,
                         "KIRCHHOFF_power_flow_def" );
  }

 // --- Reference angle constraint ---
 generate_reference_angle_constraint();

 // --- KCL: node power balance at every node ---
 generate_node_balance_constraints();

 }  // end( DCNetworkBlock::generate_KIRCHHOFF_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_HVDC_nodal_constraints( bool full_formulation ) {
 auto number_nodes = get_number_nodes();
 auto & DC_lines = f_NetworkData->get_DC_lines();
 auto & HVDC_lines = f_NetworkData->get_HVDC_lines();

 const auto & start_line = f_NetworkData->get_start_line();
 const auto & end_line = f_NetworkData->get_end_line();

 // the node balances (8) of the PTDF and CYCLE formulations, at the nodes
 // of balance_row_nodes() (all of them if full_formulation)
 int nb_DCnodes = 0;
 auto nodes_vist = balance_row_nodes( f_NetworkData , full_formulation );

 for( Index n = 0 ; n < number_nodes ; ++n ) {
  if( nodes_vist[ n ] )
   ++nb_DCnodes;
 }

 if( ! nb_DCnodes )
  return;

 v_DC_HVDC_power_flow_const.resize( nb_DCnodes );

 // Add power balance equations for impacted nodes
 int iDCnode = 0;
 for( Index n = 0 ; n < number_nodes ; ++n ) {
  if( nodes_vist[ n ] ) {
   auto lfunc = new LinearFunction();

   lfunc->add_variable( &v_node_injection[ 0 ][ n ] , -1.0 );

   double eta = 1.0;
   for( auto & line_id : HVDC_lines ) {
    if( start_line[ line_id ] == n )
     lfunc->add_variable( &v_power_flow[ line_id ] , 1.0 );
    if( ! f_NetworkData->is_hypergraph() ) {
     eta = get_line_efficiency( line_id );
     if( end_line[ line_id ] == n )
      lfunc->add_variable( &v_power_flow[ line_id ] , -eta );
    }
    else {
     for( Index i = 0 ;
          i < f_NetworkData->get_end_lines()[ line_id ].size() ; ++i ) {
      if( f_NetworkData->get_end_lines()[ line_id ][ i ] == n ) {
       eta = get_line_efficiencies( line_id )[ i ];
       lfunc->add_variable( &v_power_flow[ line_id ] , -eta );
      }
     }
    }
   }
   for( auto & line_id : DC_lines ) {
    if( start_line[ line_id ] == n )
     lfunc->add_variable( &v_power_flow[ line_id ] , 1.0 );
    if( end_line[ line_id ] == n )
     lfunc->add_variable( &v_power_flow[ line_id ] , -1.0 );
   }

   v_DC_HVDC_power_flow_const[ iDCnode ].set_both( -v_ActiveDemand[ n ] );
   v_DC_HVDC_power_flow_const[ iDCnode ].set_function( lfunc );

   ++iDCnode; // update the index
  }
 }
 // Add the whole vector of constraints at once
 add_static_constraint( v_DC_HVDC_power_flow_const ,
                        "DCHVDC_power_flow_injection" );
}

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_network_cost_constraints( void )
{
 // 0 <= V_l - F_l  and  0 <= V_l + F_l  (linearization of |F_l|)
 if( ! has_network_cost() )
  return;

 const auto number_lines = get_number_lines();
 LinearFunction::v_coeff_pair vars;

 const Index two_way = v_auxiliary_variable.size();
 v_power_flow_relax_abs.resize( MAFRC_ext()[ 2 ][ two_way ] );

 for( Index line_id = 0 , k = 0 ; line_id < number_lines ; ++line_id ) {
  if( ! has_auxiliary_variable( line_id ) )
   continue;  // F_l >= 0, hence | F_l | = F_l, or no cost
  vars.push_back( std::make_pair( &v_power_flow[ line_id ] , -1.0 ) );
  vars.push_back( std::make_pair( &v_auxiliary_variable[ k ] , 1.0 ) );
  v_power_flow_relax_abs[ 0 ][ k ].set_lhs( 0.0 );
  v_power_flow_relax_abs[ 0 ][ k ].set_rhs( Inf< double >() );
  v_power_flow_relax_abs[ 0 ][ k ].set_function(
                                   new LinearFunction( std::move( vars ) ) );

  vars.push_back( std::make_pair( &v_power_flow[ line_id ] , 1.0 ) );
  vars.push_back( std::make_pair( &v_auxiliary_variable[ k ] , 1.0 ) );
  v_power_flow_relax_abs[ 1 ][ k ].set_lhs( 0.0 );
  v_power_flow_relax_abs[ 1 ][ k ].set_rhs( Inf< double >() );
  v_power_flow_relax_abs[ 1 ][ k ].set_function(
                                   new LinearFunction( std::move( vars ) ) );
  ++k;
  }

 add_static_constraint( v_power_flow_relax_abs , "power_flow_relax_abs" );

 }  // end( DCNetworkBlock::generate_network_cost_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_reference_angle_constraint( void )
{
 if( f_NetworkData->is_HVDC() )
  return;  // no angle variables for pure HVDC

 // one angle per component of the lines with nonzero susceptance: that of
 // ReferenceNode in its component, that of the lowest node in the others
 if( f_NetworkData->get_nb_connected_components() == 0 )
  f_NetworkData->identify_connected_components();

 const auto & components = f_NetworkData->get_subgraphs();
 const Index ref = f_NetworkData->get_reference_node();

 // a node that is the end of no line with nonzero susceptance is a component
 // of its own, and has no angle to fix
 std::vector< ColVariable * > reference;
 for( const auto & comp : components ) {
  const Index r = ( std::find( comp.begin() , comp.end() , ref ) !=
		    comp.end() ) ? ref : comp.front();
  if( auto theta = get_voltage_angle( r ) )
   reference.push_back( theta );
  }

 v_reference_angle_const.resize( reference.size() );
 for( Index k = 0 ; k < reference.size() ; ++k ) {
  v_reference_angle_const[ k ].set_lhs( 0.0 );
  v_reference_angle_const[ k ].set_rhs( 0.0 );
  v_reference_angle_const[ k ].set_variable( reference[ k ] );
  }

 add_static_constraint( v_reference_angle_const , "reference_angle" );

 }  // end( DCNetworkBlock::generate_reference_angle_constraint )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_node_balance_constraints( void )
{
 // KCL at every node:
 // -S_n + sum_{l: start(l)=n} F_l - sum_{l: end(l)=n} eta_l F_l = -D_n

 // the father writes the rows, with the node injection replaced by the
 // flows [see get_balance_constraint_coefficients()]
 if( f_balance_in_father )
  return;

 const auto number_nodes = get_number_nodes();
 LinearFunction::v_coeff_pair vars;

 v_KIRCHHOFF_node_balance_const.resize( number_nodes );

 for( Index n = 0 ; n < number_nodes ; ++n ) {
  vars.emplace_back( & v_node_injection[ 0 ][ n ] , -1.0 );
  node_balance_flows( n , vars );

  v_KIRCHHOFF_node_balance_const[ n ].set_both( -v_ActiveDemand[ n ] );
  v_KIRCHHOFF_node_balance_const[ n ].set_function(
                                    new LinearFunction( std::move( vars ) ) );
  }

 add_static_constraint( v_KIRCHHOFF_node_balance_const ,
                        "KIRCHHOFF_node_balance" );

 }  // end( DCNetworkBlock::generate_node_balance_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::node_balance_flows( Index n ,
                                         LinearFunction::v_coeff_pair & vars )
{
 // the flows of the KCL of node n:
 // sum_{l: start(l)=n} F_l - sum_{l: end(l)=n} eta_l F_l

 const auto & start_line = f_NetworkData->get_start_line();
 const auto & end_line = f_NetworkData->get_end_line();

 // DC lines (regular arcs, never hyperarcs)
 if( ! f_NetworkData->is_HVDC() ) {
  for( auto & l : f_NetworkData->get_DC_lines() ) {
   if( start_line[ l ] == n )
    vars.emplace_back( & v_power_flow[ l ] , 1.0 );
   double eta = get_line_efficiency( l );
   if( end_line[ l ] == n )
    vars.emplace_back( & v_power_flow[ l ] , -eta );
   }
  }

 // HVDC lines (maybe hyperarcs)
 if( ! f_NetworkData->is_DC() ) {
  for( auto & l : f_NetworkData->get_HVDC_lines() ) {
   if( start_line[ l ] == n )
    vars.emplace_back( & v_power_flow[ l ] , 1.0 );

   if( ! f_NetworkData->is_hypergraph() ) {
    double eta = get_line_efficiency( l );
    if( end_line[ l ] == n )
     vars.emplace_back( & v_power_flow[ l ] , -eta );
    }
   else {
    for( Index i = 0 ;
         i < f_NetworkData->get_end_lines()[ l ].size() ; ++i ) {
     if( f_NetworkData->get_end_lines()[ l ][ i ] == n ) {
      double eta = get_line_efficiencies( l )[ i ];
      vars.emplace_back( & v_power_flow[ l ] , -eta );
      }
     }
    }
   }
  }

 }  // end( DCNetworkBlock::node_balance_flows )

/*--------------------------------------------------------------------------*/

bool DCNetworkBlock::get_balance_constraint_coefficients( Index interval ,
							  Index node ,
							  bool reactive ,
				      std::vector< InjectionTerm > & terms ,
							  double & constant )
 const
{
 if( ( ! f_balance_in_father ) || ( interval > 0 ) || reactive ||
     ( node >= get_number_nodes() ) )
  return( false );

 // the KCL -S_n + flows = -D_n, solved for S_n: S_n = flows + D_n
 terms.clear();
 const_cast< DCNetworkBlock * >( this )->node_balance_flows( node , terms );
 constant = v_ActiveDemand.empty() ? 0.0 : v_ActiveDemand[ node ];
 return( true );

 }  // end( DCNetworkBlock::get_balance_constraint_coefficients )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_PTDF_constraints( Configuration * stcc )
{
 /* This formulation corresponds to the "PTDF + FLOW" formulation of
  * "Linear Optimal Power Flow Using Cycle Flows" of
  * Jonas Horsch, Henrik Ronellenfitsch, Dirk Witthaut, Tom Brown */

 auto number_nodes = get_number_nodes();
 if( number_nodes <= 1 )
  return;

 LinearFunction::v_coeff_pair vars;

 const auto & start_line = f_NetworkData->get_start_line();
 const auto & end_line = f_NetworkData->get_end_line();

 // Splitting DC and HVDC part- - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 auto & DC_lines = f_NetworkData->get_DC_lines();
 auto & HVDC_lines = f_NetworkData->get_HVDC_lines();

 // pure HVDC network, or no line at all: the balance of every node
 if( f_NetworkData->is_HVDC() ) {
  v_power_flow_injection_const.resize( number_nodes );

  for( Index n = 0 ; n < number_nodes ; ++n ) {
   vars.push_back( std::make_pair( &v_node_injection[ 0 ][ n ] , -1.0 ) );
   double eta = 1.0;
   for( auto & line_id : HVDC_lines ) {
    // start node
    if( start_line[ line_id ] == n )
     vars.push_back( std::make_pair( &v_power_flow[ line_id ] , 1.0 ) );

    if( ! f_NetworkData->is_hypergraph() ) {
     // if no hyperarch -> normal behavior from get_line_efficiency
     eta = get_line_efficiency( line_id );
     // efficiency of the HVDC line
     if( end_line[ line_id ] == n )
      vars.push_back( std::make_pair( &v_power_flow[ line_id ] , -eta ) );
     }
    else { // if hyperarch -> loop over v_end_lines and get_line_efficiencies
     auto & end_lines = f_NetworkData->get_end_lines()[ line_id ];
     for( Index i = 0 ; i < end_lines.size() ; ++i ) {
      if( end_lines[ i ] == n ) {
       eta = get_line_efficiencies( line_id )[ i ];
       vars.push_back( std::make_pair( &v_power_flow[ line_id ] , -eta ) );
       }
      }
     }
    }

   v_power_flow_injection_const[ n ].set_both( -v_ActiveDemand[ n ] );
   v_power_flow_injection_const[ n ].set_function(
				   new LinearFunction( std::move( vars ) ) );
   }

  add_static_constraint( v_power_flow_injection_const ,
			  "HVDC_power_flow_injection" );
 }

 // the nodal balances at the ends of the HVDC lines and at the references
 // of the components that the overall balance does not close
 if( ! f_NetworkData->is_HVDC() )
  generate_HVDC_nodal_constraints();

 // Constraints on the DC part- - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! f_NetworkData->is_HVDC() ) {  // ... if any

  // compute PTDF and, if necessary, DCDF
  SpMat PTDF_matrix = f_NetworkData->get_PTDF( DC_lines , f_tikhonov_coeff);
  if( f_NetworkData->is_DC_HVDC() )
   if( ! f_NetworkData->was_DCDF_computed( f_time_instant ,
                                           f_tikhonov_coeff ) )
    f_NetworkData->compute_DCDF( HVDC_lines , PTDF_matrix , f_time_instant ,
                                 f_tikhonov_coeff );

  // Flow limit constraints
  // one row per DC line, in the order of DC_lines: the HVDC lines have none
  v_power_flow_def.resize( DC_lines.size() );

  Index row = 0;
  for( auto & line_id : DC_lines ) {
   // TODO : verify if this does not entail a copy of the information
   // which would be inefficient
   Eigen::SparseMatrix< double > a_row =
                   PTDF_matrix.block( line_id , 0 , 1 , PTDF_matrix.cols() );

   vars.push_back( std::make_pair( &v_power_flow[ line_id ] , -1.0 ) );
   double constant_term = 0;

   // loop over all nodes
   // for( Index node_id = 0 ; node_id < number_nodes ; ++node_id ) {
   for( int k = 0 ; k < a_row.outerSize() ; ++k ) {
    for( Eigen::SparseMatrix< double >::InnerIterator it( a_row , k ) ; it ;
	 ++it ) {
     // the columns are those of the nodes that are not references
     int node_id = f_NetworkData->get_originalIdx( it.col() );
     double coefficient = round_to( it.value() , f_ptdf_round );
     // Distribution Factor Matrix
     vars.push_back( std::make_pair( &v_node_injection[ 0 ][ node_id ] ,
                                     coefficient ) );
     constant_term += coefficient * v_ActiveDemand[ node_id ];
     }
    }  // for each node

   if( f_NetworkData->is_DC_HVDC() ) {
    // DCDF has a row and a column per line, the HVDC ones included
    const auto & DCDF = f_NetworkData->get_DCDF();
    // TODO : Also only loop over the non zero entries of DCDF only ...
    for( auto & dc_line_id : HVDC_lines ) {
     double coeff = round_to( DCDF.coeff( line_id , dc_line_id ) ,
                              f_ptdf_round );
     vars.push_back( std::make_pair( &v_power_flow[ dc_line_id ] , coeff ) );
     }
    }

   // Set the constraint (AC)
   v_power_flow_def[ row ].set_function(
                                    new LinearFunction( std::move( vars ) ) );
   v_power_flow_def[ row ].set_lhs( constant_term );
   v_power_flow_def[ row++ ].set_rhs( constant_term );

   }  // end( for( DC lines ) )

  add_static_constraint( v_power_flow_def , "AC/HVDC_powerflow_def" );

  double constant_term = 0.;
  overall_balanced_const.set_function(
                               overall_balance_function( constant_term ) );
  overall_balanced_const.set_lhs( constant_term );
  overall_balanced_const.set_rhs( constant_term );
  add_static_constraint( overall_balanced_const , "overall_balanced_const" );
  }  // end( if( there are DC lines ) )
 }  // end( DCNetworkBlock::generate_PTDF_constraints )

/*--------------------------------------------------------------------------*/

LinearFunction * DCNetworkBlock::overall_balance_function(
						       double & constant_term )
{
 const auto number_nodes = get_number_nodes();
 auto lfunc = new LinearFunction();
 constant_term = 0.;
 for( Index node_id = 0 ; node_id < number_nodes ; ++node_id ) {
  lfunc->add_variable( &v_node_injection[ 0 ][ node_id ] , 1.0 );
  constant_term += v_ActiveDemand[ node_id ];
  }

 // an HVDC line delivers eta times what it takes, hence it loses
 // ( 1 - eta ) f, or adds ( eta - 1 ) f for an efficiency above 1; a
 // hyperarc delivers to each of its end nodes its own share
 for( auto hvdc_l : f_NetworkData->get_HVDC_lines() ) {
  double eta;
  if( ! f_NetworkData->is_hypergraph() )
   eta = get_line_efficiency( hvdc_l );
  else {
   const auto & etas = get_line_efficiencies( hvdc_l );
   eta = std::accumulate( etas.begin() , etas.end() , 0.0 );
   }
  if( eta != 1.0 )
   lfunc->add_variable( &v_power_flow[ hvdc_l ] , eta - 1.0 );
  }

 return( lfunc );
 }

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_bound_constraints( void )
{
 /*--------------------------------------------------------------------------*/
 /*-------------------- flow limits with/without design ---------------------*/
 /*--------------------------------------------------------------------------*/

 LinearFunction::v_coeff_pair vars;

 const auto number_lines = get_number_lines();

 /*-------------------------- with design -----------------------------------*/
 /** For lines having a design variable x_l (get_design( l ) != nullptr),
  *  impose:
  *
  *   LOWER: F_l - kappa * C_v * MinP_l * x_l >= 0
  *   UPPER: F_l - kappa * C_v * MaxP_l * x_l <= 0
  *
  *  with C_v = f_C_v_scal the factor all the flow limits are scaled by. */

 v_design_min_row.assign( number_lines , Inf< Index >() );

 if( has_design() ) {
  // only the lines that have a design variable get the upper row: giving one
  // to the others would leave rows with no term and no right-hand side. The
  // lower row goes to fewer lines still: with Pmn == 0 the design variable
  // has a zero coefficient in it whatever kappa is, and what is left is
  // F_l >= 0, the sign of the flow, which the "without design" block below
  // turns into a bound. A zero kappa does not count, since set_kappa() can
  // make it nonzero afterwards, and then the row has to be there
  v_design_row.assign( number_lines , Inf< Index >() );
  Index rows = 0 , min_rows = 0;
  for( Index l = 0 ; l < number_lines ; ++l )
   if( get_design( l ) ) {
    v_design_row[ l ] = rows++;
    if( get_min_power_flow( l ) != 0 )
     v_design_min_row[ l ] = min_rows++;
    }

  v_power_flow_limit_design_const.resize( rows );
  v_power_flow_limit_design_min_const.resize( min_rows );

  for( Index l = 0 ; l < number_lines ; ++l ) {
   ColVariable * x = get_design( l );
   if( ! x )   // no design on this line:
    continue;  // handled in the "without design" block

   const double kappa = get_kappa( l );
   const double Pmn   = get_min_power_flow( l );
   const double Pmx   = get_max_power_flow( l );

   // the design multiplies the limits in its rows, where an infinite one
   // would be an infinite coefficient
   if( std::isinf( Pmn ) || std::isinf( Pmx ) )
    throw( std::logic_error( classname() +
			     "::generate_bound_constraints: "
			     "line " +
			     std::to_string( l ) +
			     " has a design "
			     "variable and an infinite flow limit, which is "
			     "not supported" ) );

   // LOWER:  F_l - kappa * C_v * Pmn * x_l >= 0
   if( const Index min_row = v_design_min_row[ l ] ;
       min_row < Inf< Index >() ) {
    vars.emplace_back( & v_power_flow[ l ] , 1.0 );
    vars.emplace_back( x , - kappa * f_C_v_scal * Pmn );
    v_power_flow_limit_design_min_const[ min_row ].set_lhs( 0.0 );
    v_power_flow_limit_design_min_const[ min_row ].set_rhs( Inf< double >() );
    v_power_flow_limit_design_min_const[ min_row ].set_function(
                                   new LinearFunction( std::move( vars ) ) );
    }

   // UPPER:  F_l - kappa * C_v * Pmx * x_l <= 0
   const Index row = v_design_row[ l ];
   vars.emplace_back( & v_power_flow[ l ] , 1.0 );
   vars.emplace_back( x , - kappa * f_C_v_scal * Pmx );
   v_power_flow_limit_design_const[ row ].set_lhs( -Inf< double >() );
   v_power_flow_limit_design_const[ row ].set_rhs( 0.0 );
   v_power_flow_limit_design_const[ row ].set_function(
                                   new LinearFunction( std::move( vars ) ) );
   }

  add_static_constraint( v_power_flow_limit_design_const ,
			 "Power_flow_limit_design" );

  if( min_rows )
   add_static_constraint( v_power_flow_limit_design_min_const ,
			  "Power_flow_limit_design_min" );
  }

 /*------------------------- without design ---------------------------------*/
 /** For lines with no design variable (get_design( l ) == nullptr),
  *  impose the standard box:
  *
  *      kappa * C_v * MinP_l  <=  F_l  <=  kappa * C_v * MaxP_l
  *
  *  A line that has a design variable but no lower row (see above) gets the
  *  lower half of the same box, its upper half being the design row:
  *
  *      kappa * C_v * MinP_l  <=  F_l  */

 // a line needs the box when it has no design variable at all, or when it
 // has one but its lower row degenerated into the sign of the flow
 bool needs_box = false;
 for( Index l = 0 ; ( l < number_lines ) && ( ! needs_box ) ; ++l )
  needs_box = ( ! get_design( l ) ) ||
              ( v_design_min_row[ l ] == Inf< Index >() );

 if( needs_box ) {
  v_power_flow_limit_const.resize( number_lines );

  for( Index l = 0 ; l < number_lines ; ++l ) {
   const bool design = ( get_design( l ) != nullptr );

   // a line with a design variable and a lower row is entirely fenced by
   // rows: it has nothing to do here
   if( design && ( v_design_min_row[ l ] < Inf< Index >() ) )
    continue;

   const double kappa = get_kappa( l );
   v_power_flow_limit_const[ l ].set_lhs(
     kappa_bound( kappa * f_C_v_scal , get_min_power_flow( l ) ) );
   v_power_flow_limit_const[ l ].set_rhs(
     design ? Inf< double >()
	    : kappa_bound( kappa * f_C_v_scal , get_max_power_flow( l ) ) );
   v_power_flow_limit_const[ l ].set_variable( &v_power_flow[ l ] );
   }

  add_static_constraint( v_power_flow_limit_const , "Power_flow_limit" );
  }
 }  // end( DCNetworkBlock::generate_bound_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::generate_objective( Configuration * objc )
{
 if( objective_generated() )  // Objective has already been generated
  return;                     // nothing to do

 LinearFunction::v_coeff_pair vars;

 if( has_network_cost() ) {
  const auto & nc = f_NetworkData->get_network_cost();
  auto nl = get_number_lines();
  vars.resize( nl );
 
  for( Index line_id = 0 , k = 0 ; line_id < nl ; ++line_id )
   vars[ line_id ] = std::make_pair( has_auxiliary_variable( line_id )
				       ? &v_auxiliary_variable[ k++ ]
				       : &v_power_flow[ line_id ] ,
				     nc[ line_id ] );
  }

 auto lf = new LinearFunction( std::move( vars ) );
 lf->set_constant_term( f_ConstTerm );

 objective.set_function( lf );
 objective.set_sense( Objective::eMin );

 this->set_objective( &objective , eNoMod );  // set Block objective

 set_objective_generated();

 }  // end( DCNetworkBlock::generate_objective )

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

Solution * DCNetworkBlock::get_Solution( Configuration * csolc ,
					 bool emptys )
{
 Index wsol = 7;
 if( ( ! csolc ) && f_BlockConfig )
  csolc = f_BlockConfig->f_solution_Configuration;

 if( auto config = dynamic_cast< SimpleConfiguration< int > * >( csolc ) )
  wsol = config->f_value;

 // call the method of the base class
 auto * sol = dynamic_cast< DCNetworkBlockSolution * >(
			     NetworkBlock::get_Solution( csolc , emptys ) );
 assert( sol );

 if( wsol & 2 )
  sol->v_flow.resize( get_number_lines() );

 if( wsol & 4 )
  sol->v_cost.resize( get_number_lines() );

 if( ! emptys )
  sol->read( this );

 return( sol );

 }  // end( DCNetworkBlock::get_Solution )

/*--------------------------------------------------------------------------*/

NetworkBlockSolution * DCNetworkBlock::new_Solution( void ) const {
 return( new DCNetworkBlockSolution() );
 }

/*--------------------------------------------------------------------------*/
/*----------------- METHODS FOR CHECKING THE DCNetworkBlock ----------------*/
/*--------------------------------------------------------------------------*/

bool DCNetworkBlock::is_feasible( bool useabstract , Configuration * fsbc )
{
 // Retrieve the tolerance and the type of violation.
 double tol = DefaultFeasTol;
 bool rel_viol = true;

 // Try to extract, from "c", the parameters that determine feasibility.
 // If it succeeds, it sets the values of the parameters and returns
 // true. Otherwise, it returns false.
 auto extract_parameters = [ & tol , & rel_viol ]( Configuration * c )
  -> bool {
  if( auto tc = dynamic_cast< SimpleConfiguration< double > * >( c ) ) {
   tol = tc->f_value;
   return( true );
   }
  if( auto tc = dynamic_cast< SimpleConfiguration<
                                     std::pair< double , int > > * >( c ) ) {
   tol = tc->f_value.first;
   rel_viol = tc->f_value.second;
   return( true );
   }
  return( false );
  };

 if( ( ! extract_parameters( fsbc ) ) && f_BlockConfig )
  // if the given Configuration is not valid, try the one from the BlockConfig
  extract_parameters( f_BlockConfig->f_is_feasible_Configuration );

 return(
  NetworkBlock::is_feasible( useabstract )
  // Variables
  && ColVariable::is_feasible( v_node_injection , tol )
  && ColVariable::is_feasible( v_power_flow , tol )
  && ColVariable::is_feasible( v_auxiliary_variable , tol )
  && ColVariable::is_feasible( v_cycle_flow , tol )
  && ColVariable::is_feasible( v_voltage_angle , tol )
  // Constraints
  && RowConstraint::is_feasible( v_power_flow_limit_const , tol , rel_viol )
  && RowConstraint::is_feasible( v_power_flow_limit_design_const , tol ,
         rel_viol )
  && RowConstraint::is_feasible( v_power_flow_limit_design_min_const , tol ,
         rel_viol )
  && RowConstraint::is_feasible( v_power_flow_injection_const , tol ,
         rel_viol )
  && RowConstraint::is_feasible( v_DC_HVDC_power_flow_const , tol ,
         rel_viol )
  && RowConstraint::is_feasible( v_power_flow_def , tol , rel_viol )
  && RowConstraint::is_feasible( v_power_flow_relax_abs , tol , rel_viol )
  // the overall balance is only there in some formulations, and a
  // constraint that has not been generated has nothing to be checked
  && ( ( ! overall_balanced_const.get_function() ) ||
       RowConstraint::is_feasible( overall_balanced_const , tol , rel_viol ) )
  && RowConstraint::is_feasible( node_injection_bounds_const , tol ,
         rel_viol )
  && RowConstraint::is_feasible( v_CYCLE_def_flow_const , tol , rel_viol )
  && RowConstraint::is_feasible( v_CYCLE_def_cycle_const , tol , rel_viol )
  // Kirchhoff formulation
  && RowConstraint::is_feasible( v_KIRCHHOFF_power_flow_def , tol , rel_viol )
  && RowConstraint::is_feasible( v_KIRCHHOFF_node_balance_const , tol ,
         rel_viol )
  && RowConstraint::is_feasible( v_reference_angle_const , tol , rel_viol )
  );

 }  // end( DCNetworkBlock::is_feasible )

/*--------------------------------------------------------------------------*/
/*--------- METHODS FOR LOADING, PRINTING & SAVING THE DCNetworkBlock ------*/
/*--------------------------------------------------------------------------*/

void DCNetworkData::serialize( netCDF::NcGroup & group ) const
{
 NetworkData::serialize( group );

 if( f_number_nodes == 1 )
  return;

 auto NumberLines = group.addDim( "NumberLines" , f_number_lines );
 if( f_reference_node )
  group.addDim( "ReferenceNode" , f_reference_node );

 Index time_instants = std::max( std::max( v_efficiency.shape()[ 1 ] ,
					   v_h_efficiency.size() ) ,
				 std::max( v_max_power_flow.shape()[ 1 ] ,
					   v_min_power_flow.shape()[ 1 ] ) );
 netCDF::NcDim NumberInstants;
 if( time_instants > 0 )
  NumberInstants = group.addDim( "NumberInstants" , time_instants );

 if( is_hypergraph() ) {  // an hypergraph
  auto NumberBranches = group.addDim( "NumberBranches" , f_number_branches );

  // remap v_start_line, v_end_lines and v_h_efficiency into vectors
  // f_number_branches-long, build the vector of branches id
  std::vector< Index > id( f_number_branches );
  std::vector< Index > sn( f_number_branches );
  std::vector< Index > en( f_number_branches );
  using index = typename boost::multi_array< double , 2 >::index;
  index num_inst = v_h_efficiency.size();
  const std::vector< index > size = { f_number_branches , num_inst };
  boost::multi_array< double , 2 > eff( size );

  Index curr = 0;
  for( Index i = 0 ; i < f_number_lines ; ++i )
   for( Index j = 0 ; j < v_end_lines[ i ].size() ; ++j , ++curr ) {
    id[ curr ] = i;
    sn[ curr ] = v_start_line[ i ];
    en[ curr ] = v_end_lines[ i ][ j ];
    for( index t = 0 ; t < num_inst ; ++t )
     eff[ curr ][ t ] = v_h_efficiency[ t ][ i ][ j ];
    }

  ::serialize( group , "StartLine" , netCDF::NcUint() , NumberBranches , sn );

  ::serialize( group , "EndLine" , netCDF::NcUint() , NumberBranches , en );

  ::serialize( group , "Efficiency" , netCDF::NcDouble() ,
	        { NumberBranches , NumberInstants } , eff ,
	       false , true );

  ::serialize( group , "HyperArcID" , netCDF::NcUint() , NumberBranches ,
	       id );
  }
 else {  // a regular graph
  ::serialize( group , "StartLine" , netCDF::NcUint() , NumberLines ,
               v_start_line );

  ::serialize( group , "EndLine" , netCDF::NcUint() , NumberLines ,
               v_end_line );

  ::serialize( group , "Efficiency" , netCDF::NcDouble() ,
	        { NumberLines , NumberInstants } , v_efficiency ,
	       false , true );
  }

 ::serialize( group , "MaxPowerFlow" , netCDF::NcDouble() ,
	      { NumberLines , NumberInstants } , v_max_power_flow ,
	      false , true );

 ::serialize( group , "MinPowerFlow" , netCDF::NcDouble() ,
	      { NumberLines , NumberInstants } , v_min_power_flow ,
	      false , true );

 if( ! v_line_susceptance.empty() )
  ::serialize( group , "LineSusceptance" , netCDF::NcDouble() , NumberLines ,
	       v_line_susceptance );

 ::serialize( group , "NetworkCost" , netCDF::NcDouble() , NumberLines ,
              v_network_cost );

 ::serialize( group , "LineName" , NumberLines , v_line_names );

 }  // end( DCNetworkData::serialize )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::serialize( netCDF::NcGroup & group ) const
{
 NetworkBlock::serialize( group );

 if( auto network_data = get_NetworkData() )
  // If a DCNetworkData is present, serialize it
  network_data->serialize( group );

 auto NumberNodes = group.getDim( "NumberNodes" );

 if( ! v_ActiveDemand.empty() ) {
  // This DCNetworkBlock has active demand, so it is serialized.

  if( NumberNodes.isNull() )
   /* The dimension "NumberNodes" is not present in the group (which means
    * that a DCNetworkData is not present). However, the number of nodes can
    * still be obtained from the size of the active demand vector. Notice that
    * the name "NumberNodes" is not used for this new dimension, because it
    * would indicate that a DCNetworkData is present (which is not the
    * case). Therefore, we create an alternative dimension in order to be able
    * to serialize the active demand. */
   NumberNodes = group.addDim( "__NumberNodes__" , v_ActiveDemand.size() );

  // Finally, serialize the active demand.
  ::serialize( group , "ActiveDemand" , netCDF::NcDouble() ,
               NumberNodes , v_ActiveDemand );
  }

 // the constants of the lines, if one is not 1 [see set_kappa()], over the
 // dimension "NumberLines" that the DCNetworkData has written
 if( std::any_of( v_kappa.begin() , v_kappa.end() ,
                  []( double kappa ) { return( kappa != 1 ); } ) )
  ::serialize( group , "Kappa" , netCDF::NcDouble() ,
               group.getDim( "NumberLines" ) , v_kappa );
 }  // end( DCNetworkBlock::serialize )

/*--------------------------------------------------------------------------*/
/*------------------------ METHODS FOR CHANGING DATA -----------------------*/
/*--------------------------------------------------------------------------*/

void DCNetworkBlock::set_active_demand( MF_dbl_sp values , Subset && subset ,
                                        bool ordered ,
                                        c_ModParam issuePMod ,
                                        c_ModParam issueAMod )
{
 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( "DCNetworkBlock::set_active_demand: the "
                                "span is shorter than the Subset" ) );

 if( v_ActiveDemand.empty() ) {
  if( std::all_of( values.begin() , values.begin() + subset.size() ,
                   []( double cst ) { return( cst == 0 ); } ) )
   return;

  v_ActiveDemand.resize( get_number_nodes() );
  }

 bool identical = true;
 auto values_it = values.begin();
 for( auto i : subset ) {
  if( i >= v_ActiveDemand.size() )
   throw( std::invalid_argument( "DCNetworkBlock::set_active_demand: "
                                 "invalid value in subset" ) );

  auto demand = *( values_it++ );
  if( v_ActiveDemand[ i ] != demand ) {
   identical = false;

   if( not_dry_run( issuePMod ) )  // Change the physical representation
    v_ActiveDemand[ i ] = demand;
   }
  }

 if( identical )
  return;  // nothing changes; return

 if( not_dry_run( issuePMod ) && not_dry_run( issueAMod ) &&
     constraints_generated() ) {
  std::vector< Index > modified_nodes( subset.begin() , subset.end() );
  change_active_demand_constraints( modified_nodes , issueAMod );
  }

 // Issue a Physical Modification
 if( issue_pmod( issuePMod , NetworkBlockMod::changes_of(
                 NetworkBlockMod::eSetActD ) ) ) {
  if( ! ordered )
   std::sort( subset.begin() , subset.end() );

  Block::add_Modification( std::make_shared< NetworkBlockSbstMod >(
                            this , NetworkBlockMod::eSetActD ,
                            std::move( subset ) ) ,
                           Observer::par2chnl( issuePMod ) );
  }
 }  // end( DCNetworkBlock::set_active_demand( subset ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::set_active_demand( MF_dbl_sp values , Range rng ,
                                        c_ModParam issuePMod ,
                                        c_ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_number_nodes() );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( "DCNetworkBlock::set_active_demand: the "
                                "span is shorter than the Range" ) );

 if( v_ActiveDemand.empty() ) {
  if( std::all_of( values.begin() ,
                   values.begin() + ( rng.second - rng.first ) ,
                   []( double cst ) { return( cst == 0 ); } ) )
   return;

  v_ActiveDemand.resize( get_number_nodes() );
  }

 // If nothing changes, return
 if( std::equal( values.begin() , values.begin() + ( rng.second - rng.first ) ,
                 v_ActiveDemand.begin() + rng.first ) )
  return;

 if( not_dry_run( issuePMod ) ) {
  // Change the physical representation
  std::copy( values.begin() , values.begin() + ( rng.second - rng.first ) ,
             v_ActiveDemand.begin() + rng.first );

  if( not_dry_run( issueAMod ) && constraints_generated() ) {
   std::vector< Index > modified_nodes( rng.second - rng.first );
   std::iota( modified_nodes.begin() , modified_nodes.end() , rng.first );
   change_active_demand_constraints( modified_nodes , issueAMod );
   }
  }

 // issue a Physical Modification
 if( issue_pmod( issuePMod , NetworkBlockMod::changes_of(
                 NetworkBlockMod::eSetActD ) ) )
  Block::add_Modification( std::make_shared< NetworkBlockRngdMod >( this ,
                            NetworkBlockMod::eSetActD , rng ) ,
                           Observer::par2chnl( issuePMod ) );
 } // end( DCNetworkBlock::set_active_demand( range ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::change_active_demand_constraints(
                           c_Subset & modified_nodes ,
                           c_ModParam issueAMod )
{
 // a single node has no row holding the demand
 if( get_number_nodes() <= 1 )
  return;

 // the demand is in the rows of the father, which updates them
 if( f_balance_in_father ) {
  if( f_balance_changed )
   for( auto n : modified_nodes )
    f_balance_changed( 0 , n , false );
  return;
  }

 switch( ftype ) {
  case( PTDF ):
   // a pure HVDC network has the node balances and no PTDF row
   if( f_NetworkData->is_HVDC() )
    change_DC_power_flow_injection_constraints( modified_nodes , issueAMod );
   else
    change_active_demand_constraints_PTDF( modified_nodes , issueAMod );
   break;
  case( CYCLE ):
   change_active_demand_constraints_CYCLE( modified_nodes , issueAMod );
   break;
  case( KIRCHHOFF ):
   change_active_demand_constraints_KIRCHHOFF( modified_nodes , issueAMod );
   break;
  default:
   throw( std::logic_error(
   "DCNetworkBlock::change_active_demand_constraints: unknown formulation type"
   ) );
  }
 }  // end( DCNetworkBlock::change_active_demand_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::change_active_demand_constraints_PTDF(
                           c_Subset & modified_nodes ,
                           c_ModParam issueAMod )
{
 // the whole cascade is one group, so that a Solver can change every side
 // with one call instead of paying a call per line
 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 auto & DC_lines = f_NetworkData->get_DC_lines();
 SpMat PTDF_matrix = f_NetworkData->get_PTDF( DC_lines , f_tikhonov_coeff );

 Index row = 0;  // the rows follow the order of DC_lines
 for( auto & line_id : DC_lines ) {
  double constant_term = 0.0;

  Eigen::SparseMatrix< double > a_row =
      PTDF_matrix.block( line_id , 0 , 1 , PTDF_matrix.cols() );

  for( int k = 0 ; k < a_row.outerSize() ; ++k ) {
   for( Eigen::SparseMatrix< double >::InnerIterator it( a_row , k ) ; it ;
        ++it ) {
    int node_id = f_NetworkData->get_originalIdx( it.col() );
    double coefficient = round_to( it.value() , f_ptdf_round );
    constant_term += coefficient * v_ActiveDemand[ node_id ];
        }
  }

  v_power_flow_def[ row ].set_lhs( constant_term , nAM );
  v_power_flow_def[ row++ ].set_rhs( constant_term , nAM );
 }

 double balance_const = 0.0;
 for( Index node_id = 0 ; node_id < get_number_nodes() ; ++node_id )
  balance_const += v_ActiveDemand[ node_id ];

 overall_balanced_const.set_lhs( balance_const , nAM );
 overall_balanced_const.set_rhs( balance_const , nAM );

 change_DC_HVDC_power_flow_injection_constraints( modified_nodes , nAM );

 close_channel( par2chnl( nAM ) );
}

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::change_active_demand_constraints_CYCLE(
                           c_Subset & modified_nodes ,
                           c_ModParam issueAMod )
{
 // the whole cascade is one group, so that a Solver can change every side
 // with one call instead of paying a call per line
 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 const auto number_nodes = get_number_nodes();
 const auto & start_line = f_NetworkData->get_start_line();
 const auto & end_line = f_NetworkData->get_end_line();

 auto basis = f_NetworkData->get_lines_in_cycles();
 auto lines_in_tree = f_NetworkData->get_lines_in_spanning_tree();
 const auto & parent = f_NetworkData->get_spanning_parent();

 std::vector< std::vector< Index > > tree_children( number_nodes );
 for( Index i = 0 ; i < number_nodes ; ++i ) {
  int p = parent[ i ];
  if( p >= 0 && p != static_cast< int >( i ) )
   tree_children[ p ].push_back( i );
 }

 auto & DC_lines = f_NetworkData->get_DC_lines();
 auto & HVDC_lines = f_NetworkData->get_HVDC_lines();

 int id_dc_line = 0;
 for( auto & line_id : DC_lines ) {
  double constant_term = 0.0;

  if( lines_in_tree.contains( line_id ) ) {
   int sign = -lines_in_tree[ line_id ];

   Index u = start_line[ line_id ];
   Index v = end_line[ line_id ];

   std::vector< bool > in_S( number_nodes , false );
   Index child;

   if( parent[ v ] == static_cast< int >( u ) )
    child = v;
   else if( parent[ u ] == static_cast< int >( v ) )
    child = u;
   else
    throw( std::logic_error(
     "DCNetworkBlock::change_active_demand_constraints_CYCLE: "
     "tree edge orientation inconsistent with spanning parent" ) );

   std::queue< Index > q;
   q.push( child );
   in_S[ child ] = true;

   while( ! q.empty() ) {
    Index x = q.front();
    q.pop();
    for( Index c : tree_children[ x ] ) {
     in_S[ c ] = true;
     q.push( c );
    }
   }

   for( Index i = 0 ; i < number_nodes ; ++i ) {
    if( in_S[ i ] )
     constant_term += sign * v_ActiveDemand[ i ];
   }
  }

  v_CYCLE_def_flow_const[ id_dc_line ].set_lhs( constant_term , nAM );
  v_CYCLE_def_flow_const[ id_dc_line ].set_rhs( constant_term , nAM );
  ++id_dc_line;
 }

 double balance_const = 0.0;
 for( Index node_id = 0 ; node_id < number_nodes ; ++node_id )
  balance_const += v_ActiveDemand[ node_id ];

 overall_balanced_const.set_lhs( balance_const , nAM );
 overall_balanced_const.set_rhs( balance_const , nAM );

 change_DC_HVDC_power_flow_injection_constraints( modified_nodes , nAM );

 close_channel( par2chnl( nAM ) );
}

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::change_active_demand_constraints_KIRCHHOFF(
                           c_Subset & modified_nodes ,
                           c_ModParam issueAMod )
{
 for( auto & n : modified_nodes )
  v_KIRCHHOFF_node_balance_const[ n ].set_both(
   -v_ActiveDemand[ n ] , issueAMod );
}

/*--------------------------------------------------------------------------*/


void DCNetworkBlock::change_DC_HVDC_power_flow_injection_constraints(
                           c_Subset & modified_nodes ,
                           c_ModParam issueAMod )
{
 // the whole cascade is one group, so that a Solver can change every side
 // with one call instead of paying a call per line
 // the rows exist only in the PTDF and CYCLE formulations
 if( v_DC_HVDC_power_flow_const.empty() )
  return;

 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 const auto number_nodes = get_number_nodes();
 const auto nodes_vist = balance_row_nodes( f_NetworkData ,
                         v_DC_HVDC_power_flow_const.size() == number_nodes );

 int iDCnode = 0;
 for( Index n = 0 ; n < number_nodes ; ++n ) {
  if( ! nodes_vist[ n ] )
   continue;

  if( std::find( modified_nodes.begin() , modified_nodes.end() , n ) !=
      modified_nodes.end() ) {
   v_DC_HVDC_power_flow_const[ iDCnode ].set_lhs( -v_ActiveDemand[ n ] ,
                                                  nAM );
   v_DC_HVDC_power_flow_const[ iDCnode ].set_rhs( -v_ActiveDemand[ n ] ,
                                                  nAM );
      }

  ++iDCnode;
 }

 close_channel( par2chnl( nAM ) );
}

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::set_network_cost( MF_dbl_sp values ,
                                       Subset && subset ,
                                       bool ordered ,
                                       c_ModParam issuePMod ,
                                       c_ModParam issueAMod )
{
 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( "DCNetworkBlock::set_network_cost: the "
                                "span is shorter than the Subset" ) );

 // a negative cost makes V_l >= | F_l | unbounded above in the objective
 if( std::any_of( values.begin() , values.begin() + subset.size() ,
                  []( double cst ) { return( cst < 0.0 ); } ) )
  throw( std::invalid_argument( "DCNetworkBlock::set_network_cost: a "
                                "negative cost makes the problem "
                                "unbounded" ) );

 auto & network_cost = f_NetworkData->get_network_cost();

 if( network_cost.empty() ) {
  if( std::all_of( values.begin() , values.begin() + subset.size() ,
                   []( double cst ) { return( cst == 0.0 ); } ) )
   return;

  network_cost.assign( get_number_lines() , 0.0 );
  }

 // pricing a line the abstract representation was built without has no
 // Variable to hang the cost on: a line whose flow can be negative has an
 // auxiliary Variable if and only if it has a cost, which therefore cannot
 // become zero or nonzero, and the objective of a network with no priced
 // line has no term
 if( variables_generated() ) {
  auto cost_it = values.begin();
  for( auto i : subset ) {
   if( ( i < network_cost.size() ) && ( get_min_power_flow( i ) < 0 ) &&
       ( ( network_cost[ i ] != 0.0 ) != ( *cost_it != 0.0 ) ) )
    throw( std::logic_error(
      "DCNetworkBlock::set_network_cost: the cost of a line whose flow can "
      "be negative cannot become zero or nonzero once the abstract "
      "representation has been generated, since it has its auxiliary "
      "Variable if and only if it has a cost" ) );
   ++cost_it;
   }
  }

 if( variables_generated() && objective_generated() &&
     ( ! static_cast< LinearFunction * >( objective.get_function() )
	   ->get_num_active_var() ) &&
     std::any_of( values.begin() , values.begin() + subset.size() ,
                  []( double cst ) { return( cst != 0.0 ); } ) )
  throw( std::logic_error(
   "DCNetworkBlock::set_network_cost: the abstract representation has been "
   "generated with no priced line, hence it has no auxiliary Variable to "
   "linearise the flow cost with" ) );

 bool identical = true;
 auto values_it = values.begin();
 for( auto i : subset ) {
  if( i >= network_cost.size() )
   throw( std::invalid_argument(
    "DCNetworkBlock::set_network_cost: invalid value in subset: " +
    std::to_string( i ) ) );

  if( network_cost[ i ] != *( values_it++ ) ) {
   identical = false;
   break;
   }
  }

 if( identical )
  return;

 if( not_dry_run( issuePMod ) ) {
  values_it = values.begin();
  for( auto i : subset )
   network_cost[ i ] = *( values_it++ );

  if( not_dry_run( issueAMod ) && objective_generated() ) {
   auto * lf = static_cast< LinearFunction * >( objective.get_function() );

   // the cost of a line is on V_l where its flow can be negative, on F_l
   // elsewhere [see generate_objective()]
   std::vector< ColVariable * > cost_var( get_number_lines() );
   for( Index l = 0 , k = 0 ; l < cost_var.size() ; ++l )
    cost_var[ l ] = has_auxiliary_variable( l ) ? &v_auxiliary_variable[ k++ ]
						: &v_power_flow[ l ];

   for( auto i : subset ) {
    const auto idx = lf->is_active( cost_var[ i ] );

    // one abstract Modification per element: they all go into a single
    // GroupModification, so that a Solver able to write a whole set of
    // them in one operation does that instead of one call per element
    // [see MILPSolver::process_group_modification()]
    auto nAM =
      un_ModBlock( make_par( par2mod( issueAMod ) ,
                             open_channel( par2chnl( issueAMod ) ) ) );

    if( idx == Inf< Index >() )
     throw( std::logic_error(
      "DCNetworkBlock::set_network_cost: expected Variable not found in "
      "objective." ) );

    lf->modify_coefficient( idx ,
                            network_cost[ i ] ,
                            nAM );

    close_channel( par2chnl( nAM ) );
    }
   }
  }

 if( issue_pmod( issuePMod , DCNetworkBlockMod::changes_of(
                 DCNetworkBlockMod::eSetNetCost ) ) ) {
  if( ! ordered )
   std::sort( subset.begin() , subset.end() );

  Block::add_Modification( std::make_shared< DCNetworkBlockSbstMod >(
                            this , DCNetworkBlockMod::eSetNetCost ,
                            std::move( subset ) ) ,
                           Observer::par2chnl( issuePMod ) );
  }
}  // end( DCNetworkBlock::set_network_cost( subset ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::set_network_cost( MF_dbl_sp values ,
                                       Range rng ,
                                       c_ModParam issuePMod ,
                                       c_ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_number_lines() );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( "DCNetworkBlock::set_network_cost: the "
                                "span is shorter than the Range" ) );

 c_Index sz = rng.second - rng.first;

 // a negative cost makes V_l >= | F_l | unbounded above in the objective
 if( std::any_of( values.begin() , values.begin() + sz ,
                  []( double cst ) { return( cst < 0.0 ); } ) )
  throw( std::invalid_argument( "DCNetworkBlock::set_network_cost: a "
                                "negative cost makes the problem "
                                "unbounded" ) );

 auto & network_cost = f_NetworkData->get_network_cost();

 if( network_cost.empty() ) {
  if( std::all_of( values.begin() , values.begin() + sz ,
                   []( double cst ) { return( cst == 0.0 ); } ) )
   return;

  network_cost.assign( get_number_lines() , 0.0 );
 }

 // pricing a line the abstract representation was built without has no
 // Variable to hang the cost on: a line whose flow can be negative has an
 // auxiliary Variable if and only if it has a cost, which therefore cannot
 // become zero or nonzero, and the objective of a network with no priced
 // line has no term
 if( variables_generated() )
  for( Index i = rng.first ; i < rng.second ; ++i )
   if( ( get_min_power_flow( i ) < 0 ) &&
       ( ( network_cost[ i ] != 0.0 ) !=
	 ( *( values.begin() + ( i - rng.first ) ) != 0.0 ) ) )
    throw( std::logic_error(
      "DCNetworkBlock::set_network_cost: the cost of a line whose flow can "
      "be negative cannot become zero or nonzero once the abstract "
      "representation has been generated, since it has its auxiliary "
      "Variable if and only if it has a cost" ) );

 if( variables_generated() && objective_generated() &&
     ( ! static_cast< LinearFunction * >( objective.get_function() )
	   ->get_num_active_var() ) &&
     std::any_of( values.begin() , values.begin() + sz ,
                  []( double cst ) { return( cst != 0.0 ); } ) )
  throw( std::logic_error(
   "DCNetworkBlock::set_network_cost: the abstract representation has been "
   "generated with no priced line, hence it has no auxiliary Variable to "
   "linearise the flow cost with" ) );

 if( std::equal( values.begin() ,
                 values.begin() + sz ,
                 network_cost.begin() + rng.first ) )
  return;

 if( not_dry_run( issuePMod ) ) {
  std::copy( values.begin() ,
             values.begin() + sz ,
             network_cost.begin() + rng.first );

  if( not_dry_run( issueAMod ) && objective_generated() ) {
   auto * lf = static_cast< LinearFunction * >( objective.get_function() );

   // the cost of a line is on V_l where its flow can be negative, on F_l
   // elsewhere [see generate_objective()]
   std::vector< ColVariable * > cost_var( get_number_lines() );
   for( Index l = 0 , k = 0 ; l < cost_var.size() ; ++l )
    cost_var[ l ] = has_auxiliary_variable( l ) ? &v_auxiliary_variable[ k++ ]
						: &v_power_flow[ l ];

   for( Index i = rng.first ; i < rng.second ; ++i ) {
    const auto idx = lf->is_active( cost_var[ i ] );

    // one abstract Modification per element: they all go into a single
    // GroupModification, so that a Solver able to write a whole set of
    // them in one operation does that instead of one call per element
    // [see MILPSolver::process_group_modification()]
    auto nAM =
      un_ModBlock( make_par( par2mod( issueAMod ) ,
                             open_channel( par2chnl( issueAMod ) ) ) );

    if( idx == Inf< Index >() )
     throw( std::logic_error(
      "DCNetworkBlock::set_network_cost: expected Variable not found in "
      "objective." ) );

    lf->modify_coefficient( idx ,
                            network_cost[ i ] ,
                            nAM );

    close_channel( par2chnl( nAM ) );
   }
  }
 }

 if( issue_pmod( issuePMod , DCNetworkBlockMod::changes_of(
                 DCNetworkBlockMod::eSetNetCost ) ) )
  Block::add_Modification( std::make_shared< DCNetworkBlockRngdMod >(
                            this , DCNetworkBlockMod::eSetNetCost , rng ) ,
                           Observer::par2chnl( issuePMod ) );

}  // end( DCNetworkBlock::set_network_cost( range ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::set_kappa( MF_dbl_sp values , Subset && subset ,
				bool ordered ,
                                c_ModParam issuePMod ,
                                c_ModParam issueAMod )
{
 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( "DCNetworkBlock::set_kappa: the span is "
                                "shorter than the Subset" ) );

 if( v_kappa.empty() ) {
  if( std::all_of( values.begin() , values.begin() + subset.size() ,
                   []( double cst ) { return( cst == 1 ); } ) )
   return;

  v_kappa.resize( get_number_lines() , 1 );
  }

 bool identical = true;
 auto values_it = values.begin();
 for( auto i : subset ) {
  if( i >= v_kappa.size() )
   throw( std::invalid_argument( "DCNetworkBlock::set_kappa: invalid value in"
                                 " subset: " + std::to_string( i ) ) );

  const auto kappa = *( values_it++ );
  if( v_kappa[ i ] != kappa ) {
   identical = false;
   if( not_dry_run( issuePMod ) )
    // Change the physical representation
    v_kappa[ i ] = kappa;
   }
  }

 if( identical )
  return;  // nothing changes; return

 if( not_dry_run( issuePMod ) && not_dry_run( issueAMod ) &&
     constraints_generated() ) {

  // Change the abstract representation
  std::vector< Index > modified_lines( subset.begin() , subset.end() );
  change_power_flow_limit_constraints( modified_lines , issueAMod );
  // kappa only appears in limit constraints
  }

 // issue a Physical Modification
 if( issue_pmod( issuePMod , DCNetworkBlockMod::changes_of(
                 DCNetworkBlockMod::eSetKappa ) ) ) {
  if( ! ordered )
   std::sort( subset.begin() , subset.end() );

  Block::add_Modification( std::make_shared< DCNetworkBlockSbstMod >( this ,
           DCNetworkBlockMod::eSetKappa , std::move( subset ) ) ,
                           Observer::par2chnl( issuePMod ) );
  }
 }  // end( DCNetworkBlock::set_kappa( subset ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::set_kappa( MF_dbl_sp values , Range rng ,
                                c_ModParam issuePMod , c_ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_number_lines() );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( "DCNetworkBlock::set_kappa: the span is "
                                "shorter than the Range" ) );

 if( v_kappa.empty() ) {
  if( std::all_of( values.begin() ,
                   values.begin() + ( rng.second - rng.first ) ,
                   []( double cst ) { return( cst == 1 ); } ) )
   return;

  v_kappa.resize( get_number_lines() , 1 );
  }

 // If nothing changes, return
 if( std::equal( values.begin() , values.begin() + ( rng.second - rng.first ) ,
                 v_kappa.begin() + rng.first ) )
  return;

 if( not_dry_run( issuePMod ) ) {
  // Change the physical representation
  std::copy( values.begin() , values.begin() + ( rng.second - rng.first ) ,
             v_kappa.begin() + rng.first );

  if( not_dry_run( issueAMod ) && constraints_generated() ) {
   // Change the abstract representation
   std::vector< Index > modified_lines( rng.second - rng.first );
   std::iota( modified_lines.begin() , modified_lines.end() , rng.first );
   change_power_flow_limit_constraints( modified_lines , issueAMod );
   }
  }

 // issue a Physical Modification
 if( issue_pmod( issuePMod , DCNetworkBlockMod::changes_of(
                 DCNetworkBlockMod::eSetKappa ) ) )
  Block::add_Modification( std::make_shared< DCNetworkBlockRngdMod >( this ,
               DCNetworkBlockMod::eSetKappa , rng ) ,
                           Observer::par2chnl( issuePMod ) );

 }  // end( DCNetworkBlock::set_kappa( range ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::resize( MF_dbl_sp values , Subset && subset ,
                             bool ordered , c_ModParam issuePMod ,
                             c_ModParam issueAMod )
{
 if( subset.size() > values.size() )
  throw( std::invalid_argument( classname() + "::resize: the span is shorter "
                                "than the lines it is asked to write" ) );

 // set_kappa() takes an iterator; not the virtual, as that of ACNetworkBlock
 // and of OTSNetworkBlock throws
 const std::vector< double > kappa( values.begin() ,
                                    values.begin() + subset.size() );
 DCNetworkBlock::set_kappa( MF_dbl_sp( kappa ) , std::move( subset ) ,
                            ordered ,
                            issuePMod , issueAMod );

 }  // end( DCNetworkBlock::resize( subset ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::resize( MF_dbl_sp values , Range rng ,
                             c_ModParam issuePMod , c_ModParam issueAMod )
{
 const auto end = std::min( rng.second , get_number_lines() );
 const Index n = ( end > rng.first ) ? end - rng.first : 0;
 if( n > values.size() )
  throw( std::invalid_argument( classname() + "::resize: the span is shorter "
                                "than the lines it is asked to write" ) );

 const std::vector< double > kappa( values.begin() , values.begin() + n );
 DCNetworkBlock::set_kappa( MF_dbl_sp( kappa ) , rng , issuePMod , issueAMod );

 }  // end( DCNetworkBlock::resize( range ) )

/*--------------------------------------------------------------------------*/

bool DCNetworkBlock::map_forward_physical_Modification( NetworkBlock * R3B ,
                                                        c_p_Mod mod ,
                                                        ModParam issuePMod ,
                                                        ModParam issueAMod )
{
 auto R3 = static_cast< DCNetworkBlock * >( R3B );

 if( const auto tmod = dynamic_cast< const NetworkBlockMod * >( mod ) )
  if( tmod->type() == NetworkBlockMod::eSetActD )
   return( UnitBlock::copy_R3_data< NetworkBlockRngdMod ,
                                    NetworkBlockSbstMod >(
            mod , v_ActiveDemand , get_number_nodes() , 0 ,
            [ & ]( MF_dbl_sp v , Range r ) {
             R3->set_active_demand( v , r , issuePMod , issueAMod ); } ,
            [ & ]( MF_dbl_sp v , Subset && s ) {
             R3->set_active_demand( v , std::move( s ) , false , issuePMod ,
                                    issueAMod ); } ) );

 if( const auto tmod = dynamic_cast< const DCNetworkBlockMod * >( mod ) )
  switch( tmod->type() ) {
   case( DCNetworkBlockMod::eSetKappa ):
    // resize(), as set_kappa() of some derived classes refuses to size
    return( UnitBlock::copy_R3_data< DCNetworkBlockRngdMod ,
                                     DCNetworkBlockSbstMod >(
             mod , v_kappa , get_number_lines() , 1 ,
             [ & ]( MF_dbl_sp v , Range r ) {
              R3->resize( v , r , issuePMod , issueAMod ); } ,
             [ & ]( MF_dbl_sp v , Subset && s ) {
              R3->resize( v , std::move( s ) , false , issuePMod ,
                          issueAMod ); } ) );
   case( DCNetworkBlockMod::eSetNetCost ):
    return( UnitBlock::copy_R3_data< DCNetworkBlockRngdMod ,
                                     DCNetworkBlockSbstMod >(
             mod , f_NetworkData->get_network_cost() , get_number_lines() ,
             0 ,
             [ & ]( MF_dbl_sp v , Range r ) {
              R3->set_network_cost( v , r , issuePMod , issueAMod ); } ,
             [ & ]( MF_dbl_sp v , Subset && s ) {
              R3->set_network_cost( v , std::move( s ) , false , issuePMod ,
                                    issueAMod ); } ) );
   default:
    break;
   }

 return( NetworkBlock::map_forward_physical_Modification( R3B , mod ,
                                                          issuePMod ,
                                                          issueAMod ) );
 }

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::get_resize_linearization( MF_dbl_msp msp ,
                                               c_Subset & lines , bool ) const
{
 if( lines.size() > msp.size() )
  throw( std::invalid_argument( classname() + "::get_resize_linearization: "
                                "the span is shorter than the subset it is "
                                "asked to answer for" ) );

 for( Index i = 0 ; i < lines.size() ; ++i ) {
  if( lines[ i ] >= get_number_lines() )
   throw( std::invalid_argument( classname() + "::get_resize_linearization: "
                                 "there is no line of index " +
                                 std::to_string( lines[ i ] ) ) );
  msp[ i ] = get_resize_linearization( lines[ i ] );
  }

 }  // end( DCNetworkBlock::get_resize_linearization( subset ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::get_resize_linearization( MF_dbl_msp msp ,
                                               Range rng ) const
{
 rng.second = std::min( rng.second , get_number_lines() );
 if( ( rng.first < rng.second ) && ( msp.size() < rng.second - rng.first ) )
  throw( std::invalid_argument( classname() + "::get_resize_linearization: "
                                "the span is shorter than the range it is "
                                "asked to answer for" ) );

 for( Index l = rng.first ; l < rng.second ; ++l )
  msp[ l - rng.first ] = get_resize_linearization( l );

 }  // end( DCNetworkBlock::get_resize_linearization( range ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::change_power_flow_limit_constraints(
			   c_Subset & modified_lines , c_ModParam issueAMod )
{
 // a derived class that builds its own rows, and not these, has no row here
 // to carry the kappa: rather than writing where there is nothing, say so
 if( v_power_flow_limit_const.empty() &&
     v_power_flow_limit_design_const.empty() )
  throw( std::logic_error( "DCNetworkBlock::change_power_flow_limit_"
   "constraints: there are no power flow limit rows to write the kappa in" ) );

 // the whole cascade is one group, so that a Solver can change every side
 // with one call and every coefficient with another, instead of paying a
 // call per line
 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 for( auto i : modified_lines ) {
  double kappa = get_kappa( i );

  if( get_design( i ) ) {
   // Constraints *with* design variables: the upper row, and the lower one
   // when the line has it. We only update the coefficient of x_i (which is
   // the second variable in the LF); a line whose lower fence is a bound has
   // MinP_i == 0 there, which no kappa can change

   // LOWER bound:  F_i - kappa * C_v * MinP_i * x_i >= 0
   if( const Index min_row = v_design_min_row[ i ] ;
       min_row < Inf< Index >() ) {
    double lower_coeff_x = -kappa * f_C_v_scal * get_min_power_flow( i );
    auto * lf_low = static_cast< LinearFunction * >(
	       v_power_flow_limit_design_min_const[ min_row ].get_function() );
    lf_low->modify_coefficient( 1 , lower_coeff_x , nAM );
    }

   // UPPER bound:  F_i - kappa * C_v * MaxP_i * x_i <= 0
   double upper_coeff_x = -kappa * f_C_v_scal * get_max_power_flow( i );
   auto * lf_up = static_cast< LinearFunction * >(
		 v_power_flow_limit_design_const[ v_design_row[ i ]
						   ].get_function() );
   lf_up->modify_coefficient( 1 , upper_coeff_x , nAM );
   }
  else {
   // Constraints *without* design variable: simple bounds update
   v_power_flow_limit_const[ i ].set_lhs(
     kappa_bound( kappa * f_C_v_scal , get_min_power_flow( i ) ) , nAM );
   v_power_flow_limit_const[ i ].set_rhs(
     kappa_bound( kappa * f_C_v_scal , get_max_power_flow( i ) ) , nAM );
    }
  }
 close_channel( par2chnl( nAM ) );

 }  // end( DCNetworkBlock::change_power_flow_limit_constraints )

/*--------------------------------------------------------------------------*/

void DCNetworkBlock::change_DC_power_flow_injection_constraints(
                           c_Subset & modified_nodes , c_ModParam issueAMod )
{
 if( ! f_NetworkData->is_HVDC() )
  return;

 for( auto & n : modified_nodes )
  v_power_flow_injection_const[ n ].set_both( -v_ActiveDemand[ n ] ,
                                             issueAMod );

 }  // end( DCNetworkBlock::change_DC_power_flow_injection_constraints )

/*--------------------------------------------------------------------------*/
/*------------------ METHODS OF DCNetworkBlockSolution ---------------------*/
/*--------------------------------------------------------------------------*/

void DCNetworkBlockSolution::deserialize( const netCDF::NcGroup & group )
{
 // call the method of the base class
 NetworkBlockSolution::deserialize( group );

 // "NumberLines" - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( get_number_nodes() > 1 )
  deserialize_dim( group , "NumberLines" , f_number_lines , false );

 // all optional, as serialize() writes each of them only if it is there:
 // the Solution may not hold them, and the auxiliary Variable exist only
 // if some line has a nonzero NetworkCost; each is indexed over the lines,
 // which read() and write() run over, and a scalar is refused

 // deserialize the Flow Variables- - - - - - - - - - - - - - - - - - - - - -
 ::deserialize( group , "FlowValue" , f_number_lines , v_flow );

 // deserialize the Auxiliary Variables of the cost of the flows- - - - - - -
 ::deserialize( group , "AuxiliaryValue" , f_number_lines , v_aux );

 // deserialize the Dual Prices - - - - - - - - - - - - - - - - - - - - - - -
 ::deserialize( group , "DualCost" , f_number_lines , v_cost );

 }  // end( DCNetworkBlockSolution::deserialize( NcGroup & ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlockSolution::deserialize( const netCDF::NcGroup & group ,
                                          size_t idx )
{
 // call the method of the base class
 NetworkBlockSolution::deserialize( group , idx );

 // "NumberLines" - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( get_number_nodes() > 1 )
  deserialize_dim( group , "NumberLines" , f_number_lines , false );

 std::vector< size_t > strt = { idx , 0 };
 std::vector< size_t > cnt = { 1 , f_number_lines };

 // deserialize the Flow Variables - - - - - - - - - - - - - - - - - - - - -
 auto ncVar = group.getVar( "FlowValue" );
 if( ncVar.isNull() )
  v_flow.clear();
 else {
  v_flow.resize( f_number_lines );
  ncVar.getVar( strt , cnt , v_flow.data() );
  }

 // deserialize the Auxiliary Variables of the cost of the flows- - - - - - -
 ncVar = group.getVar( "AuxiliaryValue" );
 if( ncVar.isNull() )
  v_aux.clear();
 else {
  v_aux.resize( f_number_lines );
  ncVar.getVar( strt , cnt , v_aux.data() );
  }

 // deserialize the Dual Prices- - - - - - - - - - - - - - - - - - - - - - -
 ncVar = group.getVar( "DualCost" );
 if( ncVar.isNull() )
  v_cost.clear();
 else {
  v_cost.resize( f_number_lines );
  ncVar.getVar( strt , cnt , v_cost.data() );
  }
 }  // end( DCNetworkBlockSolution::deserialize( NcGroup & , size_t ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlockSolution::read( const Block * block )
{
 // call the method of the base class
 NetworkBlockSolution::read( block );

 auto DCNB = dynamic_cast< const DCNetworkBlock * >( block );
 if( ! DCNB )
  throw( std::invalid_argument(
    "DCNetworkBlockSolution::read: block is not a DCNetworkBlock" ) );

 f_number_lines = DCNB->get_number_lines();

 if( ! v_flow.empty() ) {
  // read the flow power variables - - - - - - - - - - - - - - - - - - - - -
  auto Fl = DCNB->get_power_flow();
  for( Index l = 0 ; l < f_number_lines ; ++l )
   v_flow[ l ] = Fl[ l ].get_value();

  // the auxiliary variables V_l >= | F_l | carry the cost of the flows, and
  // a Solution without them would give back the flows with whatever value
  // they had before, hence another cost; they are held one for each line,
  // a line with no auxiliary variable having its flow, which carries
  // its cost, whenever the network has a cost, so that the Solution does
  // not depend on which lines have one, which may change with the instant
  const auto & V = DCNB->get_auxiliary_variable();
  if( ! DCNB->has_network_cost() )
   v_aux.clear();
  else {
   v_aux.resize( f_number_lines );
   for( Index l = 0 , k = 0 ; l < f_number_lines ; ++l )
    v_aux[ l ] = ( DCNB->has_auxiliary_variable( l ) ) ? V[ k++ ].get_value()
						       : v_flow[ l ];
   }
  }

 if( ! v_cost.empty() )
  // read the dual prices- - - - - - - - - - - - - - - - - - - - - - - - - -
  DCNB->get_dual_prices( v_cost );

 }  // end( DCNetworkBlockSolution::read )

/*--------------------------------------------------------------------------*/

void DCNetworkBlockSolution::write( Block * block )
{
 // call the method of the base class
 NetworkBlockSolution::write( block );

 auto DCNB = dynamic_cast< DCNetworkBlock * >( block );
 if( ! DCNB )
  throw( std::invalid_argument(
    "DCNetworkBlockSolution::write: block is not a DCNetworkBlock" ) );

 if( f_number_lines != DCNB->get_number_lines() )
  throw( std::invalid_argument(
    "DCNetworkBlockSolution::write: inconsistent lines number" ) );

 // write the flow power variables - - - - - - - - - - - - - - - - - - - - -
 if( ! v_flow.empty() )
  DCNB->set_power_flow( v_flow );

 // write the auxiliary variables of the cost of the flows- - - - - - - - - -
 if( ! v_aux.empty() ) {
  // only the lines with an auxiliary variable take their value, the flow of
  // the others coming from v_flow; a value of such a line written before
  // these lines had no auxiliary variable may exceed its flow, and the cost
  // of the difference is then lost, which happens only away from an optimum
  std::vector< double > av;
  if( v_aux.size() == f_number_lines )
   for( Index l = 0 ; l < f_number_lines ; ++l )
    if( DCNB->has_auxiliary_variable( l ) )
     av.push_back( v_aux[ l ] );
  if( ( v_aux.size() != f_number_lines ) ||
      ( DCNB->get_auxiliary_variable().size() != av.size() ) )
   throw( std::invalid_argument( "DCNetworkBlockSolution::write: "
                                 "inconsistent auxiliary variables" ) );
  DCNB->set_auxiliary_variable( av );
  }

 // write the dual prices- - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_cost.empty() )
  DCNB->set_dual_prices( v_cost );

 }  // end( DCNetworkBlockSolution::write )

/*--------------------------------------------------------------------------*/

void DCNetworkBlockSolution::serialize( netCDF::NcGroup & group ) const
{
 // call the method of the base class
 NetworkBlockSolution::serialize( group );

 // "NumberLines" - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 auto nl = group.addDim( "NumberLines" , f_number_lines );

 // serialize the Flow Variables- - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_flow.empty() )
  ::serialize< double >( group , "FlowValue" , netCDF::NcDouble() , nl ,
       v_flow );

 // serialize the Auxiliary Variables of the cost of the flows- - - - - - - -
 if( ! v_aux.empty() )
  ::serialize< double >( group , "AuxiliaryValue" , netCDF::NcDouble() , nl ,
       v_aux );

 // serialize the Dual Prices - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_cost.empty() )
  ::serialize< double >( group , "DualCost" , netCDF::NcDouble() , nl ,
       v_cost );

 }  // end( DCNetworkBlockSolution::serialize( NcGroup & ) )

/*--------------------------------------------------------------------------*/

void DCNetworkBlockSolution::serialize( netCDF::NcGroup & group ,
                                        size_t idx ) const {
 // call the method of the base class
 NetworkBlockSolution::serialize( group , idx );

 // now serialize the data structures - - - - - - - - - - - - - - - - - - - -

 netCDF::NcVar FV;  // FlowValue
 netCDF::NcVar AV;  // AuxiliaryValue
 netCDF::NcVar DC;  // DualCost

 if( idx == 0 ) {  // first call, have to initialize everything
  // "NumberLines - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  auto nl = group.addDim( "NumberLines" , f_number_lines );

  // "NumberNetworks" is mandatory, and it's checked in the base class
  auto nnw = group.getDim( "NumberNetworks" );

  if( ! v_flow.empty() )
   FV = group.addVar( "FlowValue" , netCDF::NcDouble() , { nnw , nl } );

  if( ! v_aux.empty() )
   AV = group.addVar( "AuxiliaryValue" , netCDF::NcDouble() , { nnw , nl } );

  if( ! v_cost.empty() )
   DC = group.addVar( "DualCost" , netCDF::NcDouble() , { nnw , nl } );
  }
 else {  // subsequent call, read what is supposedly already there
  if( ! v_flow.empty() )
   FV = group.getVar( "FlowValue" );

  if( ! v_aux.empty() )
   AV = group.getVar( "AuxiliaryValue" );

  if( ! v_cost.empty() )
   DC = group.getVar( "DualCost" );
  }

 std::vector< size_t > strt = { idx , 0 };
 std::vector< size_t > cnt = { 1 , f_number_lines };

 if( ! FV.isNull() )  // if power flows have to be serialised
  FV.putVar( strt , cnt , v_flow.data() );

 if( ! AV.isNull() )  // if the auxiliary variables have to be serialised
  AV.putVar( strt , cnt , v_aux.data() );

 if( ! DC.isNull() )  // if Flow Variables have to be serialised
  DC.putVar( strt , cnt , v_cost.data() );

 }  // end( DCNetworkBlockSolution::serialize( NcGroup & , size_t ) )

/*--------------------------------------------------------------------------*/

DCNetworkBlockSolution * DCNetworkBlockSolution::scale( double factor ) const
{
 // call the method of the base class, which calls clone() and therefore
 // returns a DCNetworkBlockSolution
 auto sol = dynamic_cast< DCNetworkBlockSolution * >(
                                     NetworkBlockSolution::scale( factor ) );
 assert( sol );

 if( factor == 1 )
  return( sol );

 if( ! v_flow.empty() )
  for( Index l = 0 ; l < f_number_lines ; ++l )
   sol->v_flow[ l ] *= factor;

 for( auto & v : sol->v_aux )
  v *= factor;

 if( ! v_cost.empty() )
  for( Index l = 0 ; l < f_number_lines ; ++l )
   sol->v_cost[ l ] *= factor;

 return( sol );

 }  // end( DCNetworkBlockSolution::scale )

/*--------------------------------------------------------------------------*/

void DCNetworkBlockSolution::sum( const Solution * solution ,
                                  double multiplier )
{
 // call the method of the base class
 NetworkBlockSolution::sum( solution , multiplier );

 auto DCNBS = dynamic_cast< const DCNetworkBlockSolution * >( solution );
 if( ! DCNBS )
  throw( std::invalid_argument(
    "DCNetworkBlockSolution::sum: solution not a DCNetworkBlockSolution" ) );

 if( f_number_lines != DCNBS->f_number_lines )
  throw( std::invalid_argument(
    "DCNetworkBlockSolution::sum: inconsistent lines number" ) );

 if( ! v_flow.empty() )
  for( Index l = 0 ; l < f_number_lines ; ++l )
   v_flow[ l ] += DCNBS->v_flow[ l ] * multiplier;

 if( v_aux.size() != DCNBS->v_aux.size() )
  throw( std::invalid_argument(
    "DCNetworkBlockSolution::sum: inconsistent auxiliary variables" ) );
 for( Index l = 0 ; l < v_aux.size() ; ++l )
  v_aux[ l ] += DCNBS->v_aux[ l ] * multiplier;

 if( ! v_cost.empty() )
  for( Index l = 0 ; l < f_number_lines ; ++l )
   v_cost[ l ] += DCNBS->v_cost[ l ] * multiplier;

 }  // end( DCNetworkBlockSolution::sum )

/*--------------------------------------------------------------------------*/

DCNetworkBlockSolution * DCNetworkBlockSolution::clone( bool empty ) const
{
 auto sol = new DCNetworkBlockSolution();

 if( ! empty ) {
  NetworkBlockSolution::guts_of_clone( sol );

  sol->f_number_lines = f_number_lines;
  sol->v_flow = v_flow;
  sol->v_aux = v_aux;
  sol->v_cost = v_cost;
  }

 return( sol );

 }  // end( DCNetworkBlockSolution::clone )

/*--------------------------------------------------------------------------*/
/*--------------------- End File DCNetworkBlock.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
