/*--------------------------------------------------------------------------*/
/*-------------------------- File ECNetworkBlock.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class ECNetworkBlock, which derives from NetworkBlock
 * and describes the behavior of the energy community network at a specific
 * time instant or in a time interval, i.e., a peak period that can span an
 * arbitrary number of sub time horizons, in the Unit Commitment problem.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __ECNetworkBlock
 #define __ECNetworkBlock
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "NetworkBlock.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS ECNetworkBlock --------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// an energy community NetworkBlock, i.e., an "EC" network
/** ECNetworkBlock derives from NetworkBlock and represents a number of users
 * with no pre-installed electrical generators who join to create an energy
 * community. Each user, connected to the public grid through its
 * Point-of-Delivery (PoD), is billed for the energy that it consumes and
 * sells. Under the umbrella of the formal entity Energy Community, the
 * aggregation of the users is awarded an economic benefit proportional to the
 * energy shared among the users, i.e., the energy that in each time step is
 * produced and sold by users within the community. */

class ECNetworkBlock : public NetworkBlock
{
/*--------------------------------------------------------------------------*/
/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types
 *
 * NetworkBlock defines the ECNetworkData data type, a small auxiliary class
 * to bunch the basic data of the community network.
 * @{ */

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS NetworkBlock::NetworkData ---------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
 /// auxiliary class holding basic data about the community network
 /** The ECNetworkData class is a nested sub-class which only serves to have a
  * quick way to load all the basic data that describe the energy community.
  * The rationale is that while often the network does not change during the
  * (short) time horizon of UC, it makes sense to allow for this to happen.
  * This means that individual NetworkBlock objects may in principle have
  * different ECNetworkData, but most often they can share the same. By
  * bunching all the information together we make it easy for this sharing to
  * happen. */

 class ECNetworkData : public NetworkData
 {
/*---------------- PUBLIC PART OF THE ECNetworkData CLASS ------------------*/

  public:

/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/** @name Constructor and Destructor
 * @{ */

  /// constructor of ECNetworkData, does nothing
  ECNetworkData( void ) {}

  /// copy constructor of ECNetworkData, does nothing
  explicit ECNetworkData( const NetworkData * ) {}

  /// destructor of ECNetworkData: it is virtual, and empty
  virtual ~ECNetworkData() override = default;

/** @} --------------------- OTHER INITIALIZATIONS -------------------------*/
/** @name Other initializations
 * @{ */

  /// deserialize an ECNetworkData out of a netCDF::NcGroup
  /** Deserialize an ECNetworkData out of a netCDF::NcGroup in case the
   * following variables are the same for each ECNetworkBlock of the
   * problem, so they were given just one time in the netCDF, at the head of
   * the hierarchy. The data of NetworkData::deserialize() are read first,
   * and std::invalid_argument is thrown if they have one node only, since
   * a community has at least two users. The group should also contain the
   * following:
   *
   * - The dimension "NumberIntervals" containing the number of intervals
   *   spanned by this network block; this dimension is optional, if it is
   *   not provided then it is taken to be equal to 1;
   *
   * - The variable "BuyPrice", of type netCDF::NcDouble and either of size 1
   *   or indexed over the dimension "NumberIntervals" (if "NumberIntervals"
   *   is not provided, then this variable must be of size 1). This is meant to
   *   represent the vector BuyP[ t ] that, for each time instant t, contains
   *   the tariff that the user pays to buy electricity from the public market
   *   for the corresponding time step. If "BuyPrice" has length 1 then
   *   BuyP[ t ] contains the same value for all t;
   *
   * - The variable "SellPrice", of type netCDF::NcDouble and either of size
   *   1 or indexed over the dimension "NumberIntervals" (if
   *   "NumberIntervals" is not provided, then this variable must be of size
   *   1). This is meant to represent the vector SellP[ t ] that, for each
   *   time instant t, contains the tariff that the user gains to sell
   *   electricity to the public market for the corresponding time step. If
   *   "SellPrice" has length 1 then SellP[ t ] contains the same value for
   *   all t;
   *
   * - The variable "RewardPrice", of type netCDF::NcDouble and either of size
   *   1 or indexed over the dimension "NumberIntervals" (if
   *   "NumberIntervals" is not provided, then this variable must be of size
   *   1). This is meant to represent the vector RewardP[ t ] that, for each
   *   time instant t, contains the reward benefit awarded to the energy
   *   community for the energy consumed within the community itself, for the
   *   corresponding time step. If "RewardPrice" has length 1 then
   *   RewardP[ t ] contains the same value for all t. This variable is
   *   optional: if it is not provided, RewardP[ t ] = 0 for all t, and the
   *   community is not cooperative [see is_cooperative()];
   *
   * - The variable "PeakTariff", of type netCDF::NcDouble and containing the
   *   tariff that the user pays due to the peak power;
   *
   * - The variable "PenaltyPrice", of type netCDF::NcDouble and either of
   *   size 1 or indexed over the dimension "NumberIntervals". This is meant
   *   to represent the vector PenP[ t ] that, for each time instant t,
   *   contains the tariff that the user pays on the (positive and negative)
   *   imbalance for the corresponding time step. If "PenaltyPrice" has
   *   length 1 then PenP[ t ] contains the same value for all t. This
   *   variable is optional: if it is not provided, the ECNetworkBlock does
   *   not generate the imbalance variables and the corresponding term in
   *   the objective. */

  void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/

 /// extends NetworkData::expected_dims()

 std::vector< std::string > expected_dims( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// extends NetworkData::expected_vars()

 std::vector< std::string > expected_vars( void ) const override;

/** @} ------- METHODS FOR READING THE DATA OF THE ECNetworkData -----------*/
/** @name Reading the data of the ECNetworkData
 * @{ */

  /// returns the nodes' number of the network
  /** Method for returning the nodes' number of the network. */

  Index get_number_intervals( void ) const { return( f_number_intervals ); }

/*--------------------------------------------------------------------------*/
  /// returns the energy sell price
  /** Returns the tariff that the user gains to sell electricity to the
   * public market. */

  const std::vector< double > & get_sell_price( void ) const {
   return( v_SellPrice );
   }

/*--------------------------------------------------------------------------*/
  /// returns the energy sell price
  /** Mutating accessor to the SellPrice vector; mirrors
   * DCNetworkBlock::DCNetworkData::get_network_cost(). It is intended to
   * be used by ECNetworkBlock setters to mutate the data in place when
   * scenario-dependent prices are written through register_method<>(). */

  std::vector< double > & get_sell_price( void ) { return( v_SellPrice ); }

/*--------------------------------------------------------------------------*/
  /// returns the energy buy price
  /** Returns the tariff that the user pays to buy electricity from the public
   * market. */

  const std::vector< double > & get_buy_price( void ) const {
   return( v_BuyPrice );
   }

/*--------------------------------------------------------------------------*/
  /// returns the energy buy price

  std::vector< double > & get_buy_price( void ) { return( v_BuyPrice ); }

/*--------------------------------------------------------------------------*/
  /// returns the energy reward price
  /** Returns the tariff that the user gains when it absorbs power from the
   * microgrid market / network (instead of from the public grid). */

  const std::vector< double > & get_reward_price( void ) const {
   return( v_RewardPrice );
   }

/*--------------------------------------------------------------------------*/
  /// returns the energy reward price

  std::vector< double > & get_reward_price( void ) { return( v_RewardPrice ); }

/*--------------------------------------------------------------------------*/
  /// returns the peak tariff
  /** Returns the tariff that the user pays due to the peak power. */

  double get_peak_tariff( void ) const { return( f_PeakTariff ); }

/*--------------------------------------------------------------------------*/
  /// returns the peak tariff

  double & get_peak_tariff( void ) { return( f_PeakTariff ); }

/*--------------------------------------------------------------------------*/
  /// returns the penalty price
  /** Returns the tariff that the user pays on the (positive and negative)
   * imbalance at each time horizon. The vector may be empty when no
   * penalty has been defined for this ECNetworkData; in that case the
   * ECNetworkBlock does not generate the imbalance variables. */

  const std::vector< double > & get_penalty_price( void ) const {
   return( v_PenaltyPrice );
   }

/*--------------------------------------------------------------------------*/
  /// returns the penalty price

  std::vector< double > & get_penalty_price( void ) {
   return( v_PenaltyPrice );
   }

/** @} ------------- METHODS FOR SAVING THE ECNetworkData ------------------*/
/** @name Methods for loading, printing & saving the ECNetworkData
 * @{ */

  /// serialize an ECNetworkData out of a netCDF::NcGroup
  /** Serialize an ECNetworkData out of a netCDF::NcGroup to the specific
   * format of an ECNetworkData. See NetworkBlock::deserialize( netCDF::NcGroup
   * ) for format's details of the created netCDF group. */

  virtual void serialize( netCDF::NcGroup & group ) const override;

/** @} ---------------- PROTECTED PART OF THE CLASS ------------------------*/

  protected:

/*--------------------- PROTECTED METHODS OF THE CLASS ---------------------*/

/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/

  Index f_number_intervals{};  ///< number of intervals

  /// tariff that the user pays to buy electricity at each time horizon
  std::vector< double > v_BuyPrice;

  /// tariff that the user gains to sell electricity at each time horizon
  std::vector< double > v_SellPrice;

  /// tariff that the user gains when it absorbs power from the microgrid
  /// (instead of from the public grid) at each time horizon
  std::vector< double > v_RewardPrice;

  /// tariff that the user pays due to the peak power
  double f_PeakTariff{};

  /// tariff that the user pays on the imbalance at each time horizon
  std::vector< double > v_PenaltyPrice;

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

  private:

/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/

  SMSpp_insert_in_factory_h;

/*---------------------- PRIVATE METHODS OF THE CLASS ----------------------*/

 };  // end( class( ECNetworkData ) )

/** @} ---------------------------------------------------------------------*/
/*----------------------- CONSTRUCTOR AND DESTRUCTOR -----------------------*/
/*--------------------------------------------------------------------------*/
 /** @name Constructor and Destructor
 * @{ */

 /// constructor, takes the father
 /** Constructor of ECNetworkBlock, taking possibly a pointer of its father
 * Block. */

 explicit ECNetworkBlock( Block * f_block = nullptr )
  : NetworkBlock( f_block ) , f_NetworkData( nullptr ) {}

/*--------------------------------------------------------------------------*/
 /// destructor of ECNetworkBlock

 virtual ~ECNetworkBlock() override;

/** @} ---------------------------------------------------------------------*/
/*------------------------- OTHER INITIALIZATIONS --------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 * @{ */

 /// deserialize an ECNetworkBlock out of a netCDF::NcGroup
 /** Deserialize an ECNetworkBlock out of a netCDF::NcGroup in case the
  * following variables are different for each ECNetworkBlock of the problem,
  * so they were explicitly given in each netCDF, each of which should contain
  * the following:
  *
  * - The variable "ActiveDemand", of type netCDF::NcDouble and indexed over
  *   the dimensions "NumberIntervals" and "NumberNodes".
  *   If the NetworkData object description is present in the NcGroup this
  *   is the dimension "NumberNodes", but the NetworkData object is optional
  *   and it may not be there. Thus, if "NumberNodes" is not there and
  *   "ActiveDemand" is, then the NetworkData object must have been passed by
  *   set_NetworkData(), and the number of nodes can be read via
  *   NetworkData::get_number_nodes(). However, "ActiveDemand" itself is
  *   optional. If it is not found in the NcGroup, then it must be passed
  *   (either before or after the call to deserialize()) by calling
  *   set_active_demand(). Since both groups of data
  *   are optional, the NcGroup  can actually be empty which implies that all
  *   the data will be (or have been) passed by the in-memory interface. In
  *   this case, it would clearly be preferable to *entirely avoid the NcGroup
  *   to be there*, and in fact UCBlock has provisions for the NcGroup
  *   describing the NetworkBlock to be optional [see the comments to
  *   UCBlock::deserialize()]. */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/

 // extends NetworkBlock::expected_dims()
 /* not necessary since ECNetworkBlock does not have any new dims save those
  * of the ECNetworkData that are automatically taken into account.

 std::vector< std::string > expected_dims( void ) const override;
 */

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// extends NetworkBlock::expected_vars()

 std::vector< std::string > expected_vars( void ) const override;

/*--------------------------------------------------------------------------*/
 /// loads the ECNetworkBlock instance from an input standard stream.
 /** Like load( std::istream & ), if there is any Solver attached to this
  * ECNetworkBlock then a NBModification (the "nuclear option") is issued. */

 void load( std::istream & input , char frmt = 0 ) override {
  throw( std::logic_error( "ECNetworkBlock::load() not implemented yet" ) );
  }

/*--------------------------------------------------------------------------*/
 /// generates the static variables of ECNetworkBlock
 /** The size of node injection variable is the number of intervals spanned
  * by this ECNetworkBlock by the number of nodes, which can be read via the
  * NetworkData object (either in the NcGroup or because it has been passed
  * and NumberNodes > 1), so this variable has size "NumberNodes", which can
  * be read via NetworkData::get_number_nodes(). The community scenario also
  * brings with it variables to represent the energy injected (+) or absorbed
  * (-) from both the public grid and the microgrid within the community, and
  * the peak power variables. */

 void generate_abstract_variables( Configuration * stvv = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// generate the static constraint of the ECNetworkBlock
 /** The constraints of an ECNetworkBlock are defined as below:
  *
  * - The power balance w.r.t. the load demand:
  *
  *   \f[
  *    P_{n,t}^{P+} - P_{n,t}^{P-} = S_n - D_n
  *                        \quad n \in \mathcal{N}, t \in \mathcal{T} \quad (1)
  *   \f]
  *
  * - The power dispatch cannot go beyond the peak power at the user PoD, and
  *   is calculated as:
  *
  *   \f[
  *    P_n^{mx} \geq P_{n,t}^{P+} - P_{n,t}^{P-}
  *                       \quad n \in \mathcal{N}, t \in \mathcal{T} \quad (2a)
  *   \f]
  *
  *   \f[
  *    P_n^{mx} \geq - ( P_{n,t}^{P+} - P_{n,t}^{P-} )
  *                       \quad n \in \mathcal{N}, t \in \mathcal{T} \quad (2b)
  *   \f]
  *
  * - If some "RewardPrice" is nonzero [see is_cooperative()], the energy
  *   shared within the community at each instant, one variable
  *   \f$ P^{M}_t \geq 0 \f$, is at most what the users inject and at most
  *   what they absorb:
  *
  *   \f[
  *    P^{M}_t \leq \sum_{ n \in \mathcal{N} } P_{n,t}^{P+} \; , \quad
  *    P^{M}_t \leq \sum_{ n \in \mathcal{N} } P_{n,t}^{P-}
  *                                  \quad t \in \mathcal{T} \quad (3)
  *   \f]
  *
  * - If "PenaltyPrice" is given, the aggregate exchange with the public
  *   market equals a declared one, \f$ P^{d+}_t - P^{d-}_t \f$, plus the
  *   imbalance \f$ P^{q+}_t - P^{q-}_t \f$:
  *
  *   \f[
  *    \sum_{ n \in \mathcal{N} } ( P_{n,t}^{P+} - P_{n,t}^{P-} )
  *    = P^{d+}_t - P^{d-}_t + P^{q+}_t - P^{q-}_t
  *                                  \quad t \in \mathcal{T} \quad (4)
  *   \f]
  *
  * All these variables, as well as \f$ P_{n,t}^{P+} \f$,
  * \f$ P_{n,t}^{P-} \f$ and \f$ P_n^{mx} \f$, are nonnegative; besides,
  * the node injections \f$ S_n \f$ have the bounds of
  * NetworkBlock::generate_abstract_constraints(). */

 void generate_abstract_constraints( Configuration * stcc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// generate the objective of the ECNetworkBlock
 /** Method that generates the objective of the ECNetworkBlock.
  *
  * - Objective function: the objective function of the ECNetworkBlock
  *   is
  *
  *   \f[
  *     c^{0} + \sum_{ n \in \mathcal{N} } \Bigl( \pi^{mx} P_n^{mx}
  *       + \sum_{ t \in \mathcal{T} } ( \pi^{-}_t P_{n,t}^{P-}
  *       - \pi^{+}_t P_{n,t}^{P+} ) \Bigr)
  *       - \sum_{ t \in \mathcal{T} } \pi^{r}_t P^{M}_t
  *       + \sum_{ t \in \mathcal{T} } \pi^{q}_t ( P^{q+}_t + P^{q-}_t ) \; ,
  *   \f]
  *
  *   to be minimized, where \f$ c^{0} \f$ is "ConstantTerm" [see
  *   NetworkBlock::deserialize()], added once, \f$ \pi^{mx} \f$ is
  *   "PeakTariff", \f$ \pi^{-}_t \f$ "BuyPrice", \f$ \pi^{+}_t \f$
  *   "SellPrice", \f$ \pi^{r}_t \f$ "RewardPrice" and \f$ \pi^{q}_t \f$
  *   "PenaltyPrice"; the term of \f$ P^{M}_t \f$ is there only if some
  *   reward is nonzero, and that of the imbalance only if "PenaltyPrice" is
  *   given [see generate_abstract_constraints()]. */

 void generate_objective( Configuration * objc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*---------------- Methods for checking the ECNetworkBlock -----------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for checking solution information in the ECNetworkBlock
 * @{ */

 /// returns true if the current solution is (approximately) feasible
 /** This function returns true if and only if the solution encoded in the
  * current value of the Variable of this ECNetworkBlock is approximately
  * feasible within the given tolerance. That is, a solution is considered
  * feasible if and only if
  *
  * -# each ColVariable is feasible; and
  *
  * -# the violation of each Constraint of this ECNetworkBlock is not
  *    greater than the tolerance.
  *
  * Every Constraint of this ECNetworkBlock is a RowConstraint and its
  * violation is given by either the relative (see RowConstraint::rel_viol())
  * or the absolute violation (see RowConstraint::abs_viol()), depending on
  * the Configuration that is provided.
  *
  * The tolerance and the type of violation can be provided by either \p fsbc
  * or f_BlockConfig->f_is_feasible_Configuration and they are determined as
  * follows:
  *
  * - If \p fsbc is not a nullptr and it is a pointer to a
  *   SimpleConfiguration< double >, then the tolerance is the value present
  *   in that SimpleConfiguration and the relative violation is considered.
  *
  * - If \p fsbc is not nullptr and it is a
  *   SimpleConfiguration< std::pair< double , int > >, then the tolerance is
  *   fsbc->f_value.first and the type of violation is determined by
  *   fsbc->f_value.second (any nonzero number for relative violation and
  *   zero for absolute violation);
  *
  * - Otherwise, if both f_BlockConfig and
  *   f_BlockConfig->f_is_feasible_Configuration are not nullptr and the
  *   latter is a pointer to either a SimpleConfiguration< double > or to a
  *   SimpleConfiguration< std::pair< double , int > >, then the values of the
  *   parameters are obtained analogously as above;
  *
  * - Otherwise, by default, the tolerance is 0 and the relative violation
  *   is considered.
  *
  * This function considers only the abstract representation to
  * determine if the solution is feasible. So, the parameter \p useabstract is
  * ignored. If no abstract Variable has been generated, then this
  * function returns true. Moreover, if no abstract Constraint has been
  * generated, the solution is considered to be feasible with respect to the
  * set of Variable only. Notice also that, before checking if the solution
  * satisfies a Constraint, the Constraint is computed (Constraint::compute()).
  *
  * @param useabstract This parameter is ignored.
  *
  * @param fsbc The pointer to a Configuration that specifies the tolerance
  *             and the type of violation that must be considered. */

 bool is_feasible( bool useabstract = false ,
                   Configuration * fsbc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// the node injection as a function of the Variable of the network
 /** With the balance rows in the father [see
  * NetworkBlock::set_balance_in_father()], the power balance of \p node at
  * \p interval solved for its node injection, i.e.,
  * \f$ s = P^+ - P^- + D \f$; there is no reactive power. */

 bool get_balance_constraint_coefficients( Index interval , Index node ,
					   bool reactive ,
				      std::vector< InjectionTerm > & terms ,
					   double & constant ) const override;


/*--------------------------------------------------------------------------*/
 /// returns true if the energy is shared between users in the community

 bool is_cooperative( void ) const {
  auto reward_prices = f_NetworkData->get_reward_price();
  return( std::any_of( reward_prices.begin() , reward_prices.end() ,
                       []( double cst ) { return( cst != 0 ); } ) );
 }

/** @} ---------------------------------------------------------------------*/
/*----------- METHODS FOR READING THE DATA OF THE ECNetworkBlock -----------*/
/*--------------------------------------------------------------------------*/
 /** @name Reading the data of the ECNetworkBlock
 * @{ */

 /// returns the number of nodes of the network
 /** Returns the number of nodes in the community network. If
  * get_NetworkData() returns nullptr, this is equivalent to
  * get_NetworkData()->get_number_nodes(). Otherwise, it throws an exception
  * since cannot exist an Energy Community with just one user. */

 Index get_number_nodes( void ) const override {
  if( ! f_NetworkData )
   throw( std::invalid_argument( "ECNetworkBlock::get_number_nodes: cannot "
                                 "create an Energy Community with just one "
                                 "user" ) );
  return( f_NetworkData->get_number_nodes() );
  }

/*--------------------------------------------------------------------------*/

 /// returns the number of intervals spanned by the network
 /** Method for returning the number of intervals spanned by this network. */

 Index get_number_intervals( void ) const override {
  if( ! f_NetworkData )
   return( 1 );
  return( f_NetworkData->get_number_intervals() );
  }

/*--------------------------------------------------------------------------*/
 /// returns a pointer to the ECNetworkData
 /** Return a pointer to the ECNetworkData. */

 NetworkData * get_NetworkData( void ) const override {
  return( f_NetworkData );
  }

/*--------------------------------------------------------------------------*/
 /// returns the matrix of active demands
 /** Returns the active demand for the given interval, which is assumed to
  * have size get_number_intervals() by get_number_nodes().
  *
  * @param interval The interval wrt the vector of demands for each user is
  *                 returned. */

 const double * get_active_demand( Index interval = 0 ) const override {
  if( v_ActiveDemand.empty() )
   return( nullptr );
  return( &( v_ActiveDemand.data()[ interval * get_number_nodes() ] ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the energy sell price at the given interval
 /** Returns the tariff that the user gains to sell electricity to the
  * public market at the given interval.
  *
  * @param interval The interval wrt the sell price of the energy is returned.
  */

 double get_sell_price( Index interval ) const {
  return( f_NetworkData->get_sell_price()[ interval ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the energy buy price at the given interval
 /** Returns the tariff that the user pays to buy electricity from the public
  * market at the given interval.
  *
  * @param interval The interval whose buy price of the energy is returned.
  */

 double get_buy_price( Index interval ) const {
  return( f_NetworkData->get_buy_price()[ interval ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the energy reward price at the given interval
 /** Returns the tariff that the user gains when it absorbs power from the
  * microgrid market / network (instead of from the public grid) at the given
  * interval.
  *
  * @param interval The interval whose reward price of the energy is
  *                 returned. */

 double get_reward_price( Index interval ) const {
  return( f_NetworkData->get_reward_price()[ interval ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the peak tariff
 /** Returns the tariff that the user pays due to the peak power. */

 double get_peak_tariff( void ) const {
  return( f_NetworkData->get_peak_tariff() );
  }

/*--------------------------------------------------------------------------*/
 /// returns the penalty price at the given interval
 /** Returns the tariff that the user pays on the (positive and negative)
  * imbalance at the given interval. Returns 0 when no penalty has been
  * defined for this ECNetworkData (i.e. when the imbalance variables
  * have not been generated).
  *
  * @param interval The interval wrt the penalty price is returned. */

 double get_penalty_price( Index interval ) const {
  const auto & v = f_NetworkData->get_penalty_price();
  if( v.empty() )
   return( 0.0 );
  return( v[ interval ] );
  }

/** @} ---------------------------------------------------------------------*/
/*---------- METHODS FOR READING THE Variable OF THE ECNetworkBlock --------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the Variable of the ECNetworkBlock
 * @{ */

 /// returns the vector of public power injection variables
 /** Returns the vector of public power injection variables, which is assumed
  * to have size get_number_nodes(). */

 ColVariable * get_power_injection( Index interval = 0 ) {
  if( v_power_injection.empty() )
   return( nullptr );
  return( &( v_power_injection.data()[ interval * get_number_nodes() ] ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of public power absorption variables
 /** Returns the vector of public power absorbed variables, which is assumed
  * to have size get_number_nodes(). */

 ColVariable * get_power_absorption( Index interval = 0 ) {
  if( v_power_absorption.empty() )
   return( nullptr );
  return( &( v_power_absorption.data()[ interval * get_number_nodes() ] ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of microgrid power variables
 /** The returned std::vector< ColVariable >, say S, contains the energy shared
  * variables and is indexed over get_number_intervals(). There are two
  * possible cases:
  *
  * - if V is empty(), then this variable is not defined;
  *
  * - otherwise, V must have f_numer_intervals rows and S[ i ] is the
  * energy shared within the network at the given interval. */

 const std::vector< ColVariable > & get_shared_power( void ) const {
  return( v_shared_power );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of maximum powers
 /** The returned std::vector< ColVariable >, say V, contains the maximum
  * powers of the corresponding peak power period and is indexed over the
  * dimension f_number_nodes. There are two possible cases:
  *
  * - if V is empty(), then this variable is not defined;
  *
  * - otherwise, V must have f_number_nodes rows and V[ u ] is the
  * maximum peak power for user u. */

 const std::vector< ColVariable > & get_peak_power( void ) const {
  return( v_peak_power );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of positive aggregate imbalance variables
 /** Returns a const reference to the vector of positive aggregate
  * imbalance variables. The vector is empty when no penalty has been
  * defined for the underlying ECNetworkData (i.e., when the
  * imbalance variables have not been generated); otherwise it has
  * size get_number_intervals() and entry t represents the positive
  * imbalance at time t. */

 const std::vector< ColVariable > & get_power_squilibrium_pos( void ) const {
  return( v_power_squilibrium_pos );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of negative aggregate imbalance variables
 /** Returns a const reference to the vector of negative aggregate
  * imbalance variables. The vector is empty when no penalty has been
  * defined for the underlying ECNetworkData (i.e., when the
  * imbalance variables have not been generated); otherwise it has
  * size get_number_intervals() and entry t represents the negative
  * imbalance at time t. */

 const std::vector< ColVariable > & get_power_squilibrium_neg( void ) const {
  return( v_power_squilibrium_neg );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of positive aggregate declared-dispatch variables
 /** Returns a const reference to the vector of positive aggregate
  * declared-dispatch (day-ahead bid) variables. The vector is empty when no
  * penalty has been defined (i.e., when the imbalance variables have not been
  * generated); otherwise it has size get_number_intervals() and entry t is
  * the declared aggregate export at time t. In a multi-stage stochastic
  * setting these are the first-stage-within-the-subtree decisions, shared
  * across the short-period scenarios of the same long-period one. */

 const std::vector< ColVariable > & get_power_agg_dec_pos( void ) const {
  return( v_power_agg_dec_pos );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of negative aggregate declared-dispatch variables
 /** Returns a const reference to the vector of negative aggregate
  * declared-dispatch (day-ahead bid) variables. The vector is empty when no
  * penalty has been defined; otherwise it has size get_number_intervals() and
  * entry t is the declared aggregate import at time t. */

 const std::vector< ColVariable > & get_power_agg_dec_neg( void ) const {
  return( v_power_agg_dec_neg );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------- METHODS FOR MODIFYING THE ECNetworkBlock -----------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for modifying the ECNetworkBlock
 * @{ */

 void set_NetworkData( NetworkData * nd = nullptr ) override {
  // if there was a previous ECNetworkData, and it was local, delete it
  if( f_NetworkData && f_local_NetworkData )
   delete( f_NetworkData );

  f_NetworkData = dynamic_cast< ECNetworkData * >( nd );
  f_local_NetworkData = false;
  }

/*--------------------------------------------------------------------------*/
 /// method to set the ActiveDemand
 /** The method is actually implemented since ECNetworkBlock is a concrete
  * class. */

 void set_ActiveDemand( const boost::multi_array< double , 2 > & v )
  override {
  if( v_ActiveDemand.empty() ) {
   v_ActiveDemand.resize( boost::multi_array< double , 2 >::extent_gen()
                          [ get_number_intervals() ][ get_number_nodes() ] );
   std::copy( v.data() , v.data() + v.num_elements() , v_ActiveDemand.data()
	      );
   }
  }

/** @} ---------------------------------------------------------------------*/
/*-------------------- METHODS FOR SAVING THE ECNetworkBlock ---------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for loading, printing & saving the ECNetworkBlock
 * @{ */

 /// extends Block::serialize( netCDF::NcGroup )
 /** Extends Block::serialize( netCDF::NcGroup ) to the specific format of a
  * NetworkBlock. See NetworkBlock::deserialize( netCDF::NcGroup ) for
  * details of the format of the created netCDF group. */

 void serialize( netCDF::NcGroup & group ) const override;

/*--------------------------------------------------------------------------*/
 /// returns a Solution representing the current solution of this
 /// ECNetworkBlock
 /** This is the override of NetworkBlock::get_Solution() that returns an
  * ECNetworkBlockSolution sized so as to hold the specific solution
  * information of the ECNetworkBlock. The parameter for deciding what
  * extra information must be stored is a single int value, coded
  * bitwise:
  *
  * - bit 0 (& 1) is "taken" by the base :NetworkBlock[Solution] (it
  *   controls v_node_injection)
  *
  * - bit 1 (& 2) means "store the public-market injection / absorption
  *   variables"
  *
  * - bit 2 (& 4) means "store the shared power variables"
  *
  * - bit 3 (& 8) means "store the peak power variables"
  *
  * - bit 4 (& 16) means "store the imbalance variables" (effective
  *   only when the underlying ECNetworkBlock generates them)
  *
  * The value of the configuration is taken, in order, from \p solc,
  * f_BlockConfig->f_solution_Configuration, or, as default, all bits
  * set (i.e., store everything). */

 Solution * get_Solution( Configuration * solc = nullptr ,
                          bool emptys = true ) override;

/*--------------------------------------------------------------------------*/
 /// returns an "empty" ECNetworkBlockSolution
 /** This is the override of NetworkBlock::new_Solution() that allows
  * Block-machinery to create a Solution of the "right" type, capable of
  * holding all the ECNetworkBlock-specific solution information (the
  * public-market injection / absorption variables, the shared power
  * variables, the peak power variables, and -- if present -- the positive /
  * negative aggregate imbalance variables). */

 NetworkBlockSolution * new_Solution( void ) const override;

/** @} ---------------------------------------------------------------------*/
/*------------------------ METHODS FOR CHANGING DATA -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for changing the data of the ECNetworkBlock
 *  @{ */

 /// set the active demand at the nodes specified by \p subset
 /** This function sets the active demand at each node in the given \p subset.
  * The active demand at the node whose index is specified by the i-th element
  * in \p subset is values[ i ], \p values being at least as long as \p subset
  * (std::invalid_argument is thrown if it is shorter). The parameter
  * \p ordered indicates whether the \p subset is ordered.
  *
  * @param values A span containing the active demand, at least as long as
  *               \p subset (std::invalid_argument is thrown if it is shorter).
  *
  * @param subset The indices of the nodes at which the active demand is being
  *               modified.
  *
  * @param ordered It indicates whether \p subset is ordered.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_active_demand( MF_dbl_sp values ,
                         Subset && subset ,
                         const bool ordered = false ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck ) override final;

/*--------------------------------------------------------------------------*/
 /// set the active demand at the nodes specified by \p rng
 /** This function sets the active demand at each node in the given Range
  * \p rng. For each i in the given Range (up to the number of nodes minus 1),
  * the active demand at node i is values[ i - rng.first ], \p values being at
  * least as long as what is left of \p rng (std::invalid_argument is thrown if
  * it is shorter).
  *
  * @param values A span containing the active demand, at least as long as what
  *               is left of \p rng (std::invalid_argument is thrown if it is
  *               shorter).
  *
  * @param rng A Range containing the indices of the nodes at which the active
  *        demand is being modified.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_active_demand( MF_dbl_sp values ,
                         Range rng = Range( 0 , Inf< Index >() ) ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck ) override final;

/*--------------------------------------------------------------------------*/
 /// set the buy price at the time intervals specified by \p subset
 /** This function sets the buy price at each time interval in the given
  * \p subset. The buy price at the time interval whose index is specified by
  * the i-th element in \p subset is values[ i ], \p values being at least as
  * long as \p subset (std::invalid_argument is thrown if it is shorter). The
  * parameter \p ordered indicates whether the \p subset is ordered.
  *
  * @param values A span containing the buy prices, at least as long as
  *               \p subset (std::invalid_argument is thrown if it is shorter).
  *
  * @param subset The indices of the time intervals at which the buy price is
  *               being modified.
  *
  * @param ordered It indicates whether \p subset is ordered.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_buy_price( MF_dbl_sp values ,
                     Subset && subset ,
                     const bool ordered = false ,
                     ModParam issuePMod = eNoBlck ,
                     ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the buy price at the time intervals specified by \p rng
 /** This function sets the buy price at each time interval in the given Range
  * \p rng. For each i in the given Range (up to the number of intervals minus
  * 1), the buy price at interval i is values[ i - rng.first ], \p values being
  * at least as long as what is left of \p rng (std::invalid_argument is thrown
  * if it is shorter).
  *
  * @param values A span containing the buy prices, at least as long as what is
  *               left of \p rng (std::invalid_argument is thrown if it is
  *               shorter).
  *
  * @param rng A Range containing the indices of the time intervals at which
  *        the buy price is being modified.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_buy_price( MF_dbl_sp values ,
                     Range rng = Range( 0 , Inf< Index >() ) ,
                     ModParam issuePMod = eNoBlck ,
                     ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the sell price at the time intervals specified by \p subset
 /** This function sets the sell price at each time interval in the given
  * \p subset. The sell price at the time interval whose index is specified by
  * the i-th element in \p subset is values[ i ], \p values being at least as
  * long as \p subset (std::invalid_argument is thrown if it is shorter). The
  * parameter \p ordered indicates whether the \p subset is ordered.
  *
  * @param values A span containing the sell prices, at least as long as
  *               \p subset (std::invalid_argument is thrown if it is shorter).
  *
  * @param subset The indices of the time intervals at which the sell price is
  *               being modified.
  *
  * @param ordered It indicates whether \p subset is ordered.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_sell_price( MF_dbl_sp values ,
                      Subset && subset ,
                      const bool ordered = false ,
                      ModParam issuePMod = eNoBlck ,
                      ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the sell price at the time intervals specified by \p rng
 /** This function sets the sell price at each time interval in the given Range
  * \p rng. For each i in the given Range (up to the number of intervals minus
  * 1), the sell price at interval i is values[ i - rng.first ], \p values
  * being at least as long as what is left of \p rng (std::invalid_argument is
  * thrown if it is shorter).
  *
  * @param values A span containing the sell prices, at least as long as what
  *               is left of \p rng (std::invalid_argument is thrown if it is
  *               shorter).
  *
  * @param rng A Range containing the indices of the time intervals at which
  *        the sell price is being modified.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_sell_price( MF_dbl_sp values ,
                      Range rng = Range( 0 , Inf< Index >() ) ,
                      ModParam issuePMod = eNoBlck ,
                      ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the peak tariff
 /** This function sets the (scalar) peak tariff. Only index 0 is meaningful
  * since PeakTariff is a single value: \p subset must contain 0, otherwise
  * an exception is thrown.
  *
  * @param values A span whose first element is the new peak tariff, not
  *               empty (std::invalid_argument is thrown if it is empty).
  *
  * @param subset Must contain only the index 0.
  *
  * @param ordered It indicates whether \p subset is ordered.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_peak_tariff( MF_dbl_sp values ,
                       Subset && subset ,
                       const bool ordered = false ,
                       ModParam issuePMod = eNoBlck ,
                       ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the peak tariff
 /** This function sets the (scalar) peak tariff. PeakTariff is a single
  * value, so only the index 0 is meaningful: the Range \p rng must include
  * 0, and any value outside [ 0 , 1 ) is ignored.
  *
  * @param values A span whose first element is the new peak tariff, not
  *               empty (std::invalid_argument is thrown if it is empty).
  *
  * @param rng A Range that must include the index 0.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_peak_tariff( MF_dbl_sp values ,
                       Range rng = Range( 0 , Inf< Index >() ) ,
                       ModParam issuePMod = eNoBlck ,
                       ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the constant term of the objective
 /** This function sets the (scalar) constant term added to the objective
  * function of this ECNetworkBlock. Only index 0 is meaningful: \p subset
  * must contain 0, otherwise an exception is thrown.
  *
  * @param values A span whose first element is the new constant term, not
  *               empty (std::invalid_argument is thrown if it is empty).
  *
  * @param subset Must contain only the index 0.
  *
  * @param ordered It indicates whether \p subset is ordered.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_const_term( MF_dbl_sp values ,
                      Subset && subset ,
                      const bool ordered = false ,
                      ModParam issuePMod = eNoBlck ,
                      ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the constant term of the objective
 /** This function sets the (scalar) constant term added to the objective
  * function of this ECNetworkBlock. ConstTerm is a single value, so only
  * the index 0 is meaningful: the Range \p rng must include 0, and any
  * value outside [ 0 , 1 ) is ignored.
  *
  * @param values A span whose first element is the new constant term, not
  *               empty (std::invalid_argument is thrown if it is empty).
  *
  * @param rng A Range that must include the index 0.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_const_term( MF_dbl_sp values ,
                      Range rng = Range( 0 , Inf< Index >() ) ,
                      ModParam issuePMod = eNoBlck ,
                      ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the penalty price at the time intervals specified by \p subset
 /** This function sets the penalty price at each time interval in the given
  * \p subset. The penalty price at the time interval whose index is specified
  * by the i-th element in \p subset is values[ i ], \p values being at least
  * as long as \p subset (std::invalid_argument is thrown if it is shorter).
  * The parameter \p ordered indicates whether the \p subset is ordered.
  *
  * @param values A span containing the penalty prices, at least as long as
  *               \p subset (std::invalid_argument is thrown if it is shorter).
  *
  * @param subset The indices of the time intervals at which the penalty
  *               price is being modified.
  *
  * @param ordered It indicates whether \p subset is ordered.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_penalty_price( MF_dbl_sp values ,
                         Subset && subset ,
                         const bool ordered = false ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// set the penalty price at the time intervals specified by \p rng
 /** This function sets the penalty price at each time interval in the given
  * Range \p rng. For each i in the given Range (up to the number of intervals
  * minus 1), the penalty price at interval i is values[ i - rng.first ],
  * \p values being at least as long as what is left of \p rng
  * (std::invalid_argument is thrown if it is shorter).
  *
  * @param values A span containing the penalty prices, at least as long as
  *               what is left of \p rng (std::invalid_argument is thrown if it
  *               is shorter).
  *
  * @param rng A Range containing the indices of the time intervals at which
  *        the penalty price is being modified.
  *
  * @param issuePMod It controls how physical Modification are issued.
  *
  * @param issueAMod It controls how abstract Modification are issued. */

 void set_penalty_price( MF_dbl_sp values ,
                         Range rng = Range( 0 , Inf< Index >() ) ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/** @} ---------------------------------------------------------------------*/
/*---------------------- PROTECTED PART OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED METHODS OF THE CLASS ---------------------*/
/*--------------------------------------------------------------------------*/

 ECNetworkData * get_new_NetworkData( void ) const override {
  return( new ECNetworkData() );
  }

/*--------------------------------------------------------------------------*/
 /// maps a physical Modification of this ECNetworkBlock to its copy
 /** Maps to the copy \p R3B the active demand (NetworkBlockMod eSetActD),
  * the buy, sell and penalty prices, the peak tariff and the constant term
  * (the types of ECNetworkBlockMod); anything else is passed to
  * NetworkBlock. */

 bool map_forward_physical_Modification( NetworkBlock * R3B , c_p_Mod mod ,
                                         ModParam issuePMod ,
                                         ModParam issueAMod ) override;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

/*---------------------------------- data ----------------------------------*/

 /// the ECNetworkData object
 ECNetworkData * f_NetworkData;

 /// matrix to store the demand of each node of the network for each interval
 boost::multi_array< double , 2 > v_ActiveDemand;

/*-------------------------------- variables -------------------------------*/

 /** power injected (+) by the user into the public market at each time
  * horizon that is referred to a specific peak period, i.e., a specific
  * interval in "NumberIntervals" */
 boost::multi_array< ColVariable , 2 > v_power_injection;

 /** power absorbed (-) by the user from the public market at each time
  * horizon that is referred to a specific peak period, i.e., a specific
  * interval in "NumberIntervals" */
 boost::multi_array< ColVariable , 2 > v_power_absorption;

 /// power shared into the network
 std::vector< ColVariable > v_shared_power;

 /** maximum power usage by the user at the corresponding peak period, i.e.,
  * a specific interval in "NumberIntervals" */
 std::vector< ColVariable > v_peak_power;

 /** positive aggregate imbalance of the community at each time horizon
  * that is referred to a specific peak period, i.e., a specific interval in
  * "NumberIntervals" */
 std::vector< ColVariable > v_power_squilibrium_pos;

 /** negative aggregate imbalance of the community at each time horizon
  * that is referred to a specific peak period, i.e., a specific interval in
  * "NumberIntervals" */
 std::vector< ColVariable > v_power_squilibrium_neg;

 /** positive aggregate declared-dispatch (day-ahead bid) of the community at
  * each time horizon, i.e., a specific interval in "NumberIntervals". The
  * actual aggregate export deviates from it by the imbalance variables. */
 std::vector< ColVariable > v_power_agg_dec_pos;

 /** negative aggregate declared-dispatch (day-ahead bid) of the community at
  * each time horizon, i.e., a specific interval in "NumberIntervals" */
 std::vector< ColVariable > v_power_agg_dec_neg;

/*------------------------------- constraints ------------------------------*/

 /// the power balance constraints
 boost::multi_array< FRowConstraint , 2 > power_balance_const;

 /// the aggregate power balance constraints
 std::vector< FRowConstraint > power_balance_agg_const;

 /// the shared power constraints
 boost::multi_array< FRowConstraint , 2 > power_shared_const;

 /// the peak power flow limit constraints, i.e., the constraints
 /// on the peak power at user PoD
 boost::multi_array< FRowConstraint , 3 > power_flow_limit_const;

 /// the objective function
 FRealObjective objective;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 static void static_initialization( void )
 {
  register_method< ECNetworkBlock , MF_dbl_sp , Subset && , bool >(
   "ECNetworkBlock::set_active_demand" , & ECNetworkBlock::set_active_demand );

  register_method< ECNetworkBlock , MF_dbl_sp , Range >(
   "ECNetworkBlock::set_active_demand" , & ECNetworkBlock::set_active_demand );

  register_method< ECNetworkBlock , MF_dbl_sp , Subset && , bool >(
   "ECNetworkBlock::set_buy_price" , & ECNetworkBlock::set_buy_price );

  register_method< ECNetworkBlock , MF_dbl_sp , Range >(
   "ECNetworkBlock::set_buy_price" , & ECNetworkBlock::set_buy_price );

  register_method< ECNetworkBlock , MF_dbl_sp , Subset && , bool >(
   "ECNetworkBlock::set_sell_price" , & ECNetworkBlock::set_sell_price );

  register_method< ECNetworkBlock , MF_dbl_sp , Range >(
   "ECNetworkBlock::set_sell_price" , & ECNetworkBlock::set_sell_price );

  register_method< ECNetworkBlock , MF_dbl_sp , Subset && , bool >(
   "ECNetworkBlock::set_peak_tariff" , & ECNetworkBlock::set_peak_tariff );

  register_method< ECNetworkBlock , MF_dbl_sp , Range >(
   "ECNetworkBlock::set_peak_tariff" , & ECNetworkBlock::set_peak_tariff );

  register_method< ECNetworkBlock , MF_dbl_sp , Subset && , bool >(
   "ECNetworkBlock::set_const_term" , & ECNetworkBlock::set_const_term );

  register_method< ECNetworkBlock , MF_dbl_sp , Range >(
   "ECNetworkBlock::set_const_term" , & ECNetworkBlock::set_const_term );

  register_method< ECNetworkBlock , MF_dbl_sp , Subset && , bool >(
   "ECNetworkBlock::set_penalty_price" , & ECNetworkBlock::set_penalty_price );

  register_method< ECNetworkBlock , MF_dbl_sp , Range >(
   "ECNetworkBlock::set_penalty_price" , & ECNetworkBlock::set_penalty_price );
 }

/*--------------------------------------------------------------------------*/

 };  // end( class( ECNetworkBlock ) )

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS ECNetworkBlockMod -------------------------*/
/*--------------------------------------------------------------------------*/

/// derived class from NetworkBlockMod for modifications to an ECNetworkBlock
class ECNetworkBlockMod : public NetworkBlockMod
{

 public:

 /// public enum for the types of NetworkBlockMod
 enum ECNetB_mod_type
 {
  eSetBuyP = eNetBModLastParam ,  ///< set buy-price values
  eSetSellP ,                     ///< set sell-price values
  eSetPeakT ,                     ///< set peak-tariff value
  eSetConstT ,                    ///< set objective constant term
  eSetPenaltyP ,                  ///< set penalty-price values
  eECNetBModLastParam  ///< first allowed parameter value for derived classes
  /**< Convenience value to easily allow derived classes to extend the set of
   * types of ECNetworkBlockMod. */
 };

 /// what a Modification of the given type changes
 /** What a Modification of the given type changes of the model [see
  * Modification::ModConcern], which is what changes() says and what the
  * methods that issue it ask before issuing it [see Observer::issue_pmod()].
  * When it is not known for sure that a datum only enters the sides of the
  * Constraint, its change is said to be one of the Constraint. */

 static ModConcern changes_of( int type ) {
  switch( type ) {
   case( eSetBuyP ):
   case( eSetSellP ):
   case( eSetPeakT ):
   case( eSetConstT ):
   case( eSetPenaltyP ):
    return( ePhysObj );
   default:
    return( NetworkBlockMod::changes_of( type ) );
   }
  }

 /// constructor, takes the ECNetworkBlock and the type
 ECNetworkBlockMod( ECNetworkBlock * const fblock , const int type )
  : NetworkBlockMod( fblock , type ) {
  set_changes( changes_of( type ) );
  }

 /// destructor, does nothing
 virtual ~ECNetworkBlockMod() override = default;

 /// returns the Block to which the Modification refers
 Block * get_Block( void ) const override { return( f_Block ); }

 protected:

 /// prints the ECNetworkBlockMod
 void print( std::ostream & output ) const override {
  output << "ECNetworkBlockMod[" << this << "]: ";
  switch( f_type ) {
   case( eSetBuyP ):
    output << "Set buy-price values ";
    break;
   case( eSetSellP ):
    output << "Set sell-price values ";
    break;
   case( eSetPeakT ):
    output << "Set peak-tariff value ";
    break;
   case( eSetConstT ):
    output << "Set constant term ";
    break;
   case( eSetPenaltyP ):
    output << "Set penalty-price values ";
    break;
   default:;
  }
 }

};  // end( class( ECNetworkBlockMod ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS ECNetworkBlockRngdMod -----------------------*/
/*--------------------------------------------------------------------------*/

/// derived from ECNetworkBlockMod for "ranged" modifications
class ECNetworkBlockRngdMod : public ECNetworkBlockMod
{

 public:

 /// constructor: takes the ECNetworkBlock, the type, and the range
 ECNetworkBlockRngdMod( ECNetworkBlock * const fblock , const int type ,
                        Block::Range rng )
  : ECNetworkBlockMod( fblock , type ) , f_rng( rng ) {}

 /// destructor, does nothing
 virtual ~ECNetworkBlockRngdMod() override = default;

 /// accessor to the range
 Block::c_Range & rng( void ) const { return( f_rng ); }

 protected:

 /// prints the ECNetworkBlockRngdMod
 void print( std::ostream & output ) const override {
  ECNetworkBlockMod::print( output );
  output << "[ " << f_rng.first << ", " << f_rng.second << " )" << std::endl;
 }

 Block::Range f_rng;  ///< the range

};  // end( class( ECNetworkBlockRngdMod ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS ECNetworkBlockSbstMod ----------------------*/
/*--------------------------------------------------------------------------*/

/// derived from ECNetworkBlockMod for "subset" modifications
class ECNetworkBlockSbstMod : public ECNetworkBlockMod
{

 public:

 /// constructor: takes the ECNetworkBlock, the type, and the subset
 ECNetworkBlockSbstMod( ECNetworkBlock * const fblock , const int type ,
                        Block::Subset && nms )
  : ECNetworkBlockMod( fblock , type ) , f_nms( std::move( nms ) ) {}

 /// destructor, does nothing
 virtual ~ECNetworkBlockSbstMod() override = default;

 /// accessor to the subset
 Block::c_Subset & nms( void ) const { return( f_nms ); }

 protected:

 /// prints the ECNetworkBlockSbstMod
 void print( std::ostream & output ) const override {
  ECNetworkBlockMod::print( output );
  output << "(# " << f_nms.size() << ")" << std::endl;
 }

 Block::Subset f_nms;  ///< the subset

};  // end( class( ECNetworkBlockSbstMod ) )

/*--------------------------------------------------------------------------*/
/*------------------- CLASS ECNetworkBlockSolution -------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a [NetworkBlock]Solution of an ECNetworkBlock
/** The ECNetworkBlockSolution class derives from NetworkBlockSolution and
 * adds, to the "standard" information already stored there (the node
 * injection variables of the base NetworkBlock, indexed over time
 * intervals and nodes), the other information that is specific to the
 * ECNetworkBlock, i.e.,
 *
 * - the public-market power injection variables P^{P+}_{n,t} (one value
 *   per node and time interval);
 *
 * - the public-market power absorption variables P^{P-}_{n,t} (one value
 *   per node and time interval);
 *
 * - the microgrid shared power variables P^{M}_{t} (one value per time
 *   interval);
 *
 * - the peak-power variables P^{mx}_{n} (one value per node);
 *
 * - [optionally, when imbalance variables are generated] the positive
 *   and negative aggregate imbalance variables P_sq^+_{t} and
 *   P_sq^-_{t} (one value per time interval each).
 *
 * As the parent NetworkBlockSolution, ECNetworkBlockSolution can serialize
 * its data either in the "standard" form (one netCDF::NcGroup per
 * Solution) or in the "nonstandard" / packed form (one netCDF::NcGroup
 * shared by many sibling :NetworkBlockSolution, each identified by an
 * idx). The latter is meant to mitigate the cost of having many small
 * groups in a single netCDF file. */

class ECNetworkBlockSolution : public NetworkBlockSolution
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*------------------------------- FRIENDS ----------------------------------*/

 friend ECNetworkBlock;  ///< make ECNetworkBlock friend

/*---------- CONSTRUCTING AND DESTRUCTING ECNetworkBlockSolution -----------*/

 /// constructor, does nothing
 explicit ECNetworkBlockSolution( void ) : NetworkBlockSolution() {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// deserialize an ECNetworkBlockSolution from a netCDF::NcGroup

 void deserialize( const netCDF::NcGroup & group ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// deserialize an ECNetworkBlockSolution from a "global" netCDF::NcGroup

 void deserialize( const netCDF::NcGroup & group , size_t idx ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ~ECNetworkBlockSolution() override = default;
 ///< destructor: it is virtual, and empty

/*------ METHODS DESCRIBING THE BEHAVIOR OF AN ECNetworkBlockSolution ------*/

 void read( const Block * block ) override;

 void write( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// serialize an ECNetworkBlockSolution into a netCDF::NcGroup
 /** Serialize an ECNetworkBlockSolution into a netCDF::NcGroup. The format
  * extends the one of NetworkBlockSolution, cf. the comments in
  * NetworkBlockSolution::serialize( netCDF::NcGroup & ), with the
  * following ECNetworkBlock-specific entries:
  *
  * - The variable "PowerInjection", of type netCDF::NcDouble. If the
  *   dimension "NumberInstants" is defined then it is indexed both over
  *   "NumberInstants" and "NumberNodes"; otherwise it is indexed only
  *   over "NumberNodes". PowerInjection[ t , n ] is the optimal value of
  *   the public-market injection variable for node n at time t. The
  *   variable is optional.
  *
  * - The variable "PowerAbsorption", of type netCDF::NcDouble; same
  *   indexing as PowerInjection. PowerAbsorption[ t , n ] is the
  *   optimal value of the public-market absorption variable for node n
  *   at time t. The variable is optional.
  *
  * - The variable "SharedPower", of type netCDF::NcDouble. If
  *   "NumberInstants" is defined it is indexed over it, otherwise it is
  *   a scalar (1 element). SharedPower[ t ] is the optimal value of the
  *   microgrid shared power at time t. The variable is optional.
  *
  * - The variable "PeakPower", of type netCDF::NcDouble and indexed over
  *   "NumberNodes". PeakPower[ n ] is the optimal value of the peak-power
  *   variable for node n. The variable is optional.
  *
  * - The variable "PowerSquilibriumPos" and "PowerSquilibriumNeg", of
  *   type netCDF::NcDouble. They are indexed over "NumberInstants" if
  *   defined, otherwise scalar. PowerSquilibrium*[ t ] is the optimal
  *   value of the corresponding aggregate imbalance variable at
  *   time t. Both variables are optional, and they are present only if
  *   the underlying ECNetworkBlock generates them. */

 void serialize( netCDF::NcGroup & group ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// serialize an ECNetworkBlockSolution into a "global" netCDF::NcGroup
 /** "nonstandard" version of serialize() that loads an
  * ECNetworkBlockSolution into a "global" netCDF::NcGroup, i.e., one
  * where the solution information of multiple ECNetworkBlock are stored
  * together (to avoid performance issues due to the fact that netCDF is
  * not structured to work with a large number of sub-NcGroup in a file).
  * The format extends the "nonstandard" one of NetworkBlockSolution
  * (cf. the comments in
  * NetworkBlockSolution::serialize( netCDF::NcGroup & , size_t )) with
  * the following ECNetworkBlock-specific variables, all dimensioned in
  * a way consistent with the parent's "TotalNumberInstants" and
  * "NumberNetworks":
  *
  * - The variable "PowerInjection", of type netCDF::NcDouble, indexed
  *   over "TotalNumberInstants" (or "NumberNetworks" if not defined)
  *   and "NumberNodes". PowerInjection[ t , n ] is the optimal value of
  *   the public-market injection at time t for node n. Optional.
  *
  * - The variable "PowerAbsorption", of type netCDF::NcDouble; same
  *   indexing as PowerInjection. Optional.
  *
  * - The variable "SharedPower", of type netCDF::NcDouble, indexed over
  *   "TotalNumberInstants" (or "NumberNetworks" if not defined).
  *   Optional.
  *
  * - The variable "PeakPower", of type netCDF::NcDouble, indexed over
  *   "NumberNetworks" and "NumberNodes". PeakPower[ idx , n ] is the
  *   optimal value of the peak-power variable for node n in the idx-th
  *   ECNetworkBlock. Optional.
  *
  * - The variable "PowerSquilibriumPos" and "PowerSquilibriumNeg", of
  *   type netCDF::NcDouble, indexed over "TotalNumberInstants" (or
  *   "NumberNetworks" if not defined). Optional. Note that
  *
  *       ALL THE ECNetworkBlockSolution MUST HAVE BEEN Configure-d IN
  *       THE SAME WAY, i.e., either all of them or none of them have
  *       PowerSquilibrium*. */

 void serialize( netCDF::NcGroup & group , size_t idx ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ECNetworkBlockSolution * scale( double factor ) const override;

 void sum( const Solution * solution , double multiplier ) override;

 ECNetworkBlockSolution * clone( bool empty = false ) const override;

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 void print( std::ostream & output ) const override {
  output << "ECNetworkBlockSolution [" << this << "]: " << std::endl;
  }

/*-------------------------- PROTECTED FIELDS ------------------------------*/

 boost::multi_array< double , 2 > v_power_injection;
 ///< v_power_injection[ t ][ n ] = public-market injection at node n,
 ///< time t

 boost::multi_array< double , 2 > v_power_absorption;
 ///< v_power_absorption[ t ][ n ] = public-market absorption at node n,
 ///< time t

 std::vector< double > v_shared_power;
 ///< v_shared_power[ t ] = microgrid shared power at time t

 std::vector< double > v_peak_power;
 ///< v_peak_power[ n ] = peak-power at node n

 std::vector< double > v_power_squilibrium_pos;
 ///< v_power_squilibrium_pos[ t ] = positive aggregate imbalance at
 ///< time t (empty if the ECNetworkBlock does not generate it)

 std::vector< double > v_power_squilibrium_neg;
 ///< v_power_squilibrium_neg[ t ] = negative aggregate imbalance at
 ///< time t (empty if the ECNetworkBlock does not generate it)

 std::vector< double > v_power_agg_dec_pos;
 ///< v_power_agg_dec_pos[ t ] = positive aggregate declared-dispatch (bid)
 ///< at time t (empty if the ECNetworkBlock does not generate it)

 std::vector< double > v_power_agg_dec_neg;
 ///< v_power_agg_dec_neg[ t ] = negative aggregate declared-dispatch (bid)
 ///< at time t (empty if the ECNetworkBlock does not generate it)

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/

 private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( ECNetworkBlockSolution ) )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif /* __ECNetworkBlock */

/*--------------------------------------------------------------------------*/
/*------------------------ End File ECNetworkBlock.h -----------------------*/
/*--------------------------------------------------------------------------*/
