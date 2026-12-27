/*--------------------------------------------------------------------------*/
/*-------------------------- File UnitBlock.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 *
 * Header file for the class UnitBlock, which derives from the Block, in order
 * to define a base class for any possible "unit" in a UCBlock. A unit is in
 * general a set of electrical generators tied together by some technical
 * constraints, although many units actually correspond to only one generator.
 * The base UnitBlock class only has very basic information that can
 * characterize almost any different kind of unit, which includes the length
 * of the time horizon, the number of electrical generators in the unit (one
 * by default), the default implementation of four sets of Variables: active
 * power variables, commitment variables, primary and secondary spinning
 * reserve variables, defined for each time instant in the time horizon and
 * each generator in the unit. It also outputs some general information
 * regarding how the active power and/or commitment status of the generators
 * in the unit at a given time instant impact the unit's capability of
 * satisfying inertia constraints, and the fixed consumption (if any) of the
 * generators in the unit when they are off.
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
 * \author Kostas Tavlaridis-Gyparakis \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Rafael Durbano Lobato, Antonio Frangioni,
 *                      Ali Ghezelsoflu
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __UnitBlock
 #define __UnitBlock  ///< self-identification: endif at the end of the file

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "Block.h"

#include "ColVariable.h"

#include "FRowConstraint.h"

#include "OneVarConstraint.h"

#include "Solution.h"

#include <functional>

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)

namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*------------------------- FORWARD DECLARATIONS ---------------------------*/
/*--------------------------------------------------------------------------*/

 class UnitBlockSolution;  // forward definition of UnitBlockSolution

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS UnitBlock -------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// implementation of the Block concept for "a generic unit" in UC
/** UnitBlock, which derives from the Block, defines a base class for any
 * possible "unit" that can be attached to a UCBlock. A unit is in general a
 * set of electrical generators tied together by some technical constraints,
 * although many units actually correspond to only one generator. This base
 * class only has very basic information, which can characterize almost any
 * different kind of unit:
 *
 * - The time horizon of the problem;
 *
 * - The number of generators in the unit (1 by default, see
 *   get_number_generators());
 *
 * - Whether or not the unit produces also reactive power in addition to
 *   active power.
 *
 * - A default implementation of five kinds of Variable, organized for each
 *   kind and generator in arrays of size get_time_horizon(): (i) the
 *   commitment \f$ u_{t,g} \f$ of the generators of the unit, (ii) their
 *   primary spinning reserve \f$ p^{pr}_{t,g} \f$, (iii) their secondary
 *   spinning reserve \f$ p^{sc}_{t,g} \f$, (iv) the active power
 *   \f$ p^{ac}_{t,g} \f$ they produce, positive when injected into the
 *   network and negative when absorbed, and (v) the reactive power
 *   \f$ p^{rc}_{t,g} \f$ they produce. Not all units have all kinds of
 *   Variable, except for the active power. The reserves are nonnegative and
 *   symmetric, i.e., the unit must be able to move its power by that amount
 *   both upward and downward, and each derived class enforces this through
 *   its constraints.
 *
 * Furthermore, the class outputs some general information regarding how the
 * active power and / or commitment status of each generator of the unit at a
 * given time instant impact the unit's capability of satisfying inertia
 * constraints, the fixed consumption (if any) of each generator in the unit
 * when it is off, and the levels of its storages. These are the terms with
 * which the unit enters the linking constraints of the enclosing UCBlock (see
 * UCBlock::generate_abstract_constraints()), while the complete model is
 * described in \ref ucblock_model. */

class UnitBlock : public Block
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 * @{ */

 /// constructor, takes the father block
 /** Constructor of UnitBlock, taking possibly a pointer of its father
  * Block and doing nothing. */

 explicit UnitBlock( Block * father = nullptr ) : Block( father ) ,
  f_time_horizon( 0 ) , f_number_intervals( 0 ) , reserve_vars( 0 ) ,
  f_reactive_power( false ) , AR( 0 ) {}

/*--------------------------------------------------------------------------*/
 /// destructor of UnitBlock

 virtual ~UnitBlock() override {
  for( auto & block : v_Block )
   delete( block );
  v_Block.clear();
  }

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 * @{ */

 /// extends Block::deserialize( netCDF::NcGroup )
 /** Extends Block::deserialize( netCDF::NcGroup ) to the specific format of
  * the UnitBlock. Besides the mandatory "type" attribute of any :Block, the
  * group should contain the following:
  *
  * - The dimension "TimeHorizon" containing the time horizon. The dimension
  *   is optional because the same information may be passed via the method
  *   set_time_horizon(), or directly retrieved from the father if it is a
  *   UCBlock; see the comments to set_time_horizon() for details.
  *
  * - The dimension "NumberIntervals", that is provided to allow that all
  *   time-dependent data in the UnitBlock can only change at a subset of
  *   the time instants of the time interval, being therefore
  *   piecewise-constant (possibly, constant). "NumberIntervals" should
  *   therefore be <= "TimeHorizon", with four distinct cases:
  *
  *   i)   1 < "NumberIntervals" < "TimeHorizon", which means that at some
  *        time instants, *but not all of them*, the values of some of the
  *        relevant data are changing; the intervals are then described in
  *        variable "ChangeIntervals".
  *
  *   ii) "NumberIntervals" == 1, which means that the value of each relevant
  *        data in the UnitBlock is the same for each time instant 0, ...,
  *        "TimeHorizon" - 1 in the time horizon. In this case, the variable
  *        "ChangeIntervals" (see below) is ignored.
  *
  *   iii) "NumberIntervals" == "TimeHorizon", which means that values of the
  *        relevant data changes at every time interval (in principle; of
  *        course there is nothing preventing the same value to be repeated in
  *        the netCDF input). Also in this case the variable "ChangeIntervals"
  *        is ignored, since it is useless.
  *
  *   iv)  The dimension "NumberIntervals" is not provided, which means that
  *        the values of the relevant data may be the same for each time
  *        instant (as in case ii above) or indexed over "TimeHorizon" (as in
  *        case iii above). Also in this case, of course, "ChangeIntervals"
  *        (see below) is ignored, and therefore it can (and should) not be
  *        present.
  *
  *   Note that this (together with "ChangeIntervals", if defined) obviously
  *   sets the "maximum frequency" at which data can change; if some data
  *   changes less frequently (say, it is constant), then the same value
  *   will have to be repeated. Individual data can also have specific
  *   provisions for the case where the data is all equal despite
  *   "NumberIntervals" saying differently.
  *
  * - The variable "ChangeIntervals", of type integer and indexed over the
  *   dimension "NumberIntervals". The time horizon is subdivided into
  *   NumberIntervals = k of the form [ 0 , i_0 ], [ i_0 + 1 , i_1 ], ... [
  *   i_{k-2} + 1 , "TimeHorizon" - 1 ]; "ChangeIntervals" then has to contain
  *   [ i_0 , i_1 , ... , i_{k-2} ] as the first k-1 elements. Note that,
  *   since the upper endpoint of the last interval must necessarily be
  *   "TimeHorizon" - 1, the last element of "ChangeIntervals", namely
  *   ChangeIntervals[ NumberIntervals - 1 ], is ignored and does not need
  *   to be set (although the variable has actually "NumberIntervals"
  *   elements). Anyway, the whole variable is ignored if either
  *   "NumberIntervals" <= 1 (such as if it is not defined), or
  *   "NumberIntervals" >= "TimeHorizon".
  *
  * - The dimension "NumberOutputs", the number of outputs of each generator
  *   of the unit (see get_number_outputs()). It is optional: without it each
  *   generator has the only output kElectricity, with efficiency 1, and the
  *   two variables below are not read.
  *
  * - The variable "OutputCarrier", of type netCDF::NcString and indexed over
  *   "NumberOutputs": OutputCarrier[ k ] is the carrier of output k (see
  *   get_output_carrier()), the same for all the generators of the unit. It
  *   can also be indexed over the generators of the unit and over
  *   "NumberOutputs", OutputCarrier[ g , k ] being then the carrier of output
  *   k of generator g, when the generators are not on the same carrier (the
  *   inputs and the outputs of a ConversionUnitBlock). It is mandatory if
  *   "NumberOutputs" is there.
  *
  * - The variable "OutputEfficiency", of type netCDF::NcDouble and indexed
  *   over "TimeHorizon" and "NumberOutputs": OutputEfficiency[ t , k ] is the
  *   efficiency \f$ \eta_{t,g,k} \f$ of output k at time t (see
  *   get_output_efficiency()), the same for all the generators of the unit.
  *   It can also be indexed over "TimeHorizon", the generators and
  *   "NumberOutputs", OutputEfficiency[ t , g , k ] being then that of
  *   output k of generator g. The first dimension can have size 1, in which
  *   case the efficiency is the same at every time instant, and so can the
  *   one of the generators, in which case it is the same for all of them. It
  *   is mandatory if "NumberOutputs" is there. The number of the generators
  *   is checked by the UCBlock, once the unit is read (see check_outputs()).
  *
  * - The optional scalar variable "Scale", of type netCDF::NcDouble, finite
  *   and not negative: the number of identical copies of the unit (see
  *   replicate()), which sets both the weights of the Block in place of the
  *   attributes "ObjectiveWeight" and "ConstraintsWeight" of
  *   Block::deserialize(); if it is not there, the weights are those of the
  *   attributes, 1 if they are not there either. The weights are written as
  *   the attributes [see Block::serialize()]. */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/

 /// extends Block::expected_dims()

 std::vector< std::string > expected_dims( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// extends Block::expected_vars()

 std::vector< std::string > expected_vars( void ) const override;

/*--------------------------------------------------------------------------*/
 /// generates the Variable of the base UnitBlock, i.e., none
 /** The base UnitBlock has no Variable of its own: each derived class
  * generates those of its units. */

 void generate_abstract_variables( Configuration * stvv = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*------------ METHODS FOR READING THE DATA OF THE UnitBlock ---------------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the data of the UnitBlock
 *
 * These methods allow to read data that must be common to (in principle) all
 * the kind of electrical generation units, i.e.:
 *
 * - the time horizon
 *
 * - fixed consumption when the unit is off;
 *
 * - the contribution to the inertia depending on the commitment status;
 *
 * - the contribution to the inertia depending on the active power produced.
 *
 * Note that most of this data is optional, and only "few" of the UnitBlock
 * actually have it. Hence, no data structures are defined by the base
 * UnitBlock class: the methods have a default implementation returning an
 * empty vector, and derived classes will have to handle their own data (if
 * any).
 * @{ */

 /// returns the time horizon of the problem
 Index get_time_horizon( void ) const { return( f_time_horizon ); }

/*--------------------------------------------------------------------------*/
 /// returns the number of electrical generators of each unit in the problem
 /** Returns the number of electrical generators for this UnitBlock. Since in
  * most of the cases, each unit has only one electrical generator, this
  * method in the base UnitBlock class returns to one by default. Therefore,
  * for all the units that have only one generator, the implementation of
  * this method is already done right in the base UnitBlock class. The units
  * that have more than one electrical generator (tied together by technical
  * constraints) will have to handle this number by their-self. */

 virtual Index get_number_generators( void ) const { return( 1 ); }

/*--------------------------------------------------------------------------*/
 /** @name The outputs of the generators
  *
  * The active power \f$ p_{t,g} \f$ of a generator is the only Variable of
  * its energy balance, but it may enter the balance of more than one energy
  * carrier (electricity, heat, gas, hydrogen, ...), each with its own
  * efficiency: output k of generator g gives
  * \f$ \eta_{t,g,k} \, p_{t,g} \f$ to the carrier
  * get_output_carrier( g , k ), at the node of the generator on that carrier
  * (see "GeneratorNode" in UCBlock::deserialize()). An efficiency may be
  * negative, which is how what the generator consumes is written: a gas
  * turbine of efficiency \f$ e \f$ has the outputs "electricity", with
  * \f$ \eta = 1 \f$, and "gas", with \f$ \eta = - 1 / e \f$, and an
  * electrolyzer of efficiency \f$ e \f$ has "hydrogen", with
  * \f$ \eta = 1 \f$, and "electricity", with \f$ \eta = - 1 / e \f$; the
  * active power is then the main product, and its bounds are those of the
  * unit. The UCBlock reads the outputs with these methods
  * and writes each term in the balance of its carrier; an output on a
  * carrier that the UCBlock does not have, or where the generator has no
  * node, is ignored.
  *
  * The names of the carriers are free, but the standard ones below are
  * those that all the UnitBlock use: in particular, kElectricity is the
  * carrier 0 of the UCBlock, whatever name this gives to it. By default a
  * generator has the only output kElectricity with efficiency 1, i.e., the
  * single-carrier model; the outputs given in the netCDF group of the unit
  * (see deserialize()) replace that default, and a :UnitBlock that computes
  * its efficiencies by itself redefines the three methods.
  * @{ */

 static constexpr const char * kElectricity = "electricity";
 static constexpr const char * kHeat = "heat";
 static constexpr const char * kGas = "gas";
 static constexpr const char * kHydrogen = "hydrogen";

 /// returns the number of outputs of the given generator

 virtual Index get_number_outputs( Index generator = 0 ) const {
  return( v_output_carrier.empty() ? 1 : f_number_outputs );
  }

 /// returns the carrier of output k of the given generator

 virtual std::string get_output_carrier( Index generator , Index k ) const {
  if( v_output_carrier.empty() )
   return( kElectricity );
  return( v_output_carrier[ ( f_output_generators > 1 ? generator : 0 ) *
			    f_number_outputs + k ] );
  }

 /// returns the efficiency of output k of the given generator at time t

 virtual double get_output_efficiency( Index t , Index generator ,
                                       Index k ) const {
  if( v_output_efficiency.empty() )
   return( 1 );
  const auto shp = v_output_efficiency.shape();
  return( v_output_efficiency[ shp[ 0 ] > 1 ? t : 0 ]
	                     [ shp[ 1 ] > 1 ? generator : 0 ][ k ] );
  }

 /// checks that the outputs given per generator fit the generators
 /** Throws std::invalid_argument if "OutputCarrier" or "OutputEfficiency"
  * have been given per generator (see deserialize()) over a number of
  * generators other than get_number_generators(), which the UCBlock calls
  * once the unit is read, the number of the generators of a :UnitBlock being
  * known only after its own data. */

 void check_outputs( void ) const;

/** @} ---------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
 /// returns the fixed consumption of the given generator
 /** This method returns a pointer to the array containing the fixed
  * consumption \f$ P^{au}_{t,g} \geq 0 \f$ of the given \p generator at
  * all time instants, i.e., the power it absorbs when it is off: being C
  * the value returned by this method, C[ t ] is the fixed consumption of
  * the given \p generator at the time instant t, for each t in
  * { 0 , ..., time_horizon - 1 }. The enclosing UCBlock puts the term
  * \f$ - P^{au}_{t,g} ( 1 - u_{t,g} ) \f$ in the node injection constraint
  * (1) of UCBlock::generate_abstract_constraints(), and only if the
  * generator has commitment variables (see get_commitment()), a generator
  * without them being always on; the fixed consumption is an active power,
  * and does not enter the reactive rows.
  *
  * The default implementation of the method returns nullptr (no fixed
  * consumption); derived classes will have to handle their own data (if
  * any).
  *
  * @param generator The index of the generator whose fixed consumption is
  *                  desired. */

 virtual const double * get_fixed_consumption( Index generator ) const {
  return( nullptr );
  }

/*--------------------------------------------------------------------------*/
 /// returns the inertia commitment of the given generator
 /** This method returns a pointer to the array containing the contribution
  * \f$ h^u_{t,g} \f$ to inertia of the given \p generator per unit of
  * commitment (the constants to be multiplied by the commitment variables
  * returned by get_commitment()) at all time instants: being C the value
  * returned by this method, C[ t ] is the inertia the generator gives at the
  * time instant t, for each t in { 0 , ..., time_horizon - 1 }, whenever it
  * is on (typically \f$ 1.2 H_t \hat P^{mx}_t \f$ for a synchronous machine
  * of inertia constant \f$ H_t \f$ and rated power \f$ \hat P^{mx}_t \f$,
  * see the inertia constraints (4) of
  * UCBlock::generate_abstract_constraints()).
  *
  * The default implementation of the method returns nullptr, meaning no
  * contribution of this kind; derived classes will have to handle their
  * own data (if any).
  *
  * @param generator The index of the generator whose inertia commitment is
  *                  desired. */

 virtual const double * get_inertia_commitment( Index generator ) const {
  return( nullptr );
  }

/*--------------------------------------------------------------------------*/
 /// returns the inertia power of the given generator
 /** This method returns a pointer to the array containing the contribution
  * \f$ h^p_{t,g} \f$ to inertia of the given \p generator per unit of
  * active power (the constants to be multiplied by the active power
  * variables returned by get_active_power()) at all time instants: being P
  * the value returned by this method, P[ t ] is that of the time instant t,
  * for each t in { 0 , ..., time_horizon - 1 } (typically \f$ 1.2 H_t \f$
  * for a turbine or an intermittent unit of inertia constant \f$ H_t \f$,
  * see the inertia constraints (4) of
  * UCBlock::generate_abstract_constraints()).
  *
  * The default implementation of the method returns nullptr, meaning no
  * contribution of this kind (as for a BatteryUnitBlock, which gives no
  * inertia); derived classes will have to handle their own data (if any).
  *
  * @param generator The index of the generator whose inertia power is
  *                  desired. */

 virtual const double * get_inertia_power( Index generator ) const {
  return( nullptr );
  }

/*--------------------------------------------------------------------------*/
 /// returns the minimum power of \p generator at time \p t

 virtual double get_min_power( Index t , Index generator = 0 ) const {
  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the maximum power of \p generator at time \p t

 virtual double get_max_power( Index t , Index generator = 0 ) const {
  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the minimum reactive power of \p generator at time \p t

 virtual double get_min_reactive_power( Index t , Index generator = 0 )
  const {
  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the maximum reactive power of \p generator at time \p t

 virtual double get_max_reactive_power( Index t , Index generator = 0 )
  const {
  return( 0 );
  }

/** @} ---------------------------------------------------------------------*/
/*------------- METHODS FOR READING THE Variable OF THE UnitBlock ----------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the Variable of the UnitBlock
 *
 * These methods allow to read the four groups of Variable that any UnitBlock
 * in principle has (although some may not):
 *
 * - commitment variables;
 *
 * - primary spinning reserve variables;
 *
 * - secondary spinning reserve variables;
 *
 * - active power variables.
 *
 * - reactive power variables.
 * @{ */

 /// returns the array of commitment variables
 /** This method returns a pointer to the array containing the commitment
  * variables of the given \p generator at all time instants. Being C the
  * value returned by this method, C[ t ] is the commitment variable at time t
  * for each t in {0, ..., time_horizon - 1}.
  *
  * The default implementation of this method returns nullptr; and derived
  * classes will have to handle the commitment variable (if any).
  *
  * A unit whose generators share one commitment returns it for one of them
  * only, and nullptr for the others, which the UCBlock then treats as
  * generators without commitment: a linking row that holds two of them,
  * say the inertia requirement of a zone that contains their nodes, would
  * otherwise hold the same Variable twice, which a LinearFunction does not
  * allow. The terms of the commitment in the linking rows, i.e., the fixed
  * consumption [see get_fixed_consumption()] and the inertia per unit of
  * commitment [see get_inertia_commitment()], are then data of that one
  * generator, and counted at its node (see ConversionUnitBlock).
  *
  * @param generator The index of the generator whose commitment variables are
  *                  desired. */

 virtual ColVariable * get_commitment( Index generator ) {
  return( nullptr );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// like get_commitment(), but returns a const * so that it can be const

 const ColVariable * get_const_commitment( Index generator ) const
 {
  // this is a dirty trick: casting away const-ness to be able to call the
  // standard version of the method; however, this allows to avoid to
  // redefine the *const_* version in derived classes, assuming of course
  // that their methods will do nothing except returning the pointer

  return( const_cast< UnitBlock * >( this )->get_commitment( generator ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the array of primary spinning reserve variables
 /** This method returns a pointer to the array containing the primary
  * spinning reserve variables of the given \p generator at all time
  * instants. Being R the value returned by this method, R[t] is the primary
  * spinning reserve variable at time t for each t in { 0 , ... ,
  * time_horizon - 1 }.
  *
  * The default implementation of this method returns nullptr; and derived
  * classes will have to handle the primary spinning reserve variable (if
  * any).
  *
  * @param generator The index of the generator whose primary spinning reserve
  *                  variables are desired. */

 virtual ColVariable * get_primary_spinning_reserve( Index generator ) {
  return( nullptr );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// like get_primary_spinning_reserve(), but returns a const *

 const ColVariable * get_const_primary_spinning_reserve( Index generator )
  const {
  // this is a dirty trick: casting away const-ness to be able to call the
  // standard version of the method; however, this allows to avoid to
  // redefine the *const_* version in derived classes, assuming of course
  // that their methods will do nothing except returning the pointer

  return( const_cast< UnitBlock * >( this )->get_primary_spinning_reserve(
							       generator ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the array of secondary spinning reserve variables
 /** This method returns a pointer to the array containing the secondary
  * spinning reserve variables of the given \p generator at all time
  * instants. Being R the value returned by this method, R[t] is the secondary
  * spinning reserve variable at time t for each t in { 0 , ... ,
  * time_horizon - 1 }.
  *
  * The default implementation of this method returns nullptr; and derived
  * classes will have to handle the secondary spinning reserve variable (if
  * any).
  *
  * @param generator The index of the generator whose secondary spinning
  *                  reserve variables are desired. */

 virtual ColVariable * get_secondary_spinning_reserve( Index generator ) {
  return( nullptr );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// like get_secondary_spinning_reserve(), but returns a const *

 const ColVariable * get_const_secondary_spinning_reserve( Index generator )
  const {
  // this is a dirty trick: casting away const-ness to be able to call the
  // standard version of the method; however, this allows to avoid to
  // redefine the *const_* version in derived classes, assuming of course
  // that their methods will do nothing except returning the pointer

  return( const_cast< UnitBlock * >( this )->get_secondary_spinning_reserve(
							       generator ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the array of active power variables
 /** This method returns a pointer to the array containing the active power
  * variables of the given \p generator at all time instants. Being P the
  * value returned by this method, P[t] is the active power variable at time t
  * for each t in { 0 , ... , time_horizon - 1 }.
  *
  * The default implementation of this method returns nullptr; and derived
  * classes will have to handle the active power variable (if any).
  *
  * @param generator The index of the generator whose active power variables
  *                  are desired. */

 virtual ColVariable * get_active_power( Index generator ) {
  return( nullptr );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// like get_active_power(), but returns a const * so that it can be const

 const ColVariable * get_const_active_power( Index generator ) const {
  // this is a dirty trick: casting away const-ness to be able to call the
  // standard version of the method; however, this allows to avoid to
  // redefine the *const_* version in derived classes, assuming of course
  // that their methods will do nothing except returning the pointer

  return( const_cast< UnitBlock * >( this )->get_active_power( generator ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns true if the units of this UnitBlock are committed
 /** Returns true if this UnitBlock has commitment Variable, i.e., if the
  * units it describes are switched on and off rather than being always on.
  *
  * This is a property of the *data*, not of the abstract representation:
  * unlike get_commitment(), which is a Variable and therefore only exists
  * once the latter has been generated, this can be asked at any time, which
  * is what whoever has to decide what a Solution of this UnitBlock is made
  * of needs [see get_Solution()]. The base class has no commitment, a
  * :UnitBlock whose units are committed says so. */

 virtual bool has_commitment( void ) const { return( false ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns true if this UnitBlock has primary spinning reserve Variable
 /** Returns true if this UnitBlock has primary spinning reserve Variable,
  * i.e., if the enclosing UCBlock asked for them [see set_reserve_vars()]
  * and the units can provide them: as has_commitment(), this is a property
  * of the data and can be asked before the abstract representation is
  * generated. A :UnitBlock that cannot provide the reserve, whatever it is
  * asked, says so by redefining this. */

 virtual bool has_primary_reserve( void ) const {
  return( reserve_vars & 1u );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns true if this UnitBlock has secondary spinning reserve Variable

 virtual bool has_secondary_reserve( void ) const {
  return( reserve_vars & 2u );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns true if this UnitBlock has reactive power Variable
 /** Returns true if this UnitBlock has reactive power Variable, i.e., if the
  * enclosing UCBlock asked for them [see set_reactive_power()] and the units
  * can produce them; as has_commitment(), it is a property of the data. A
  * :UnitBlock that produces no reactive power, whatever it is asked, says so
  * by redefining this. */

 virtual bool has_reactive_power( void ) const {
  return( f_reactive_power );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of reactive power variables
 /** The base UnitBlock class does not handle reactive power variables, so
  *  this method always returns nullptr. */

 virtual ColVariable * get_reactive_power( Index generator ) {
  return( nullptr );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// like get_reactive_power(), but returns a const * so that it can be const

 const ColVariable * get_const_reactive_power( Index generator ) const { 
  // this is a dirty trick: casting away const-ness to be able to call the
  // standard version of the method; however, this allows to avoid to
  // redefine the *const_* version in derived classes, assuming of course
  // that their methods will do nothing except returning the pointer

  return( const_cast< UnitBlock * >( this )->get_reactive_power( generator )
	  );
  }

/*--------------------------------------------------------------------------*/
 /// returns the number of storages of this UnitBlock
 /** A storage is anything in the unit whose level carries over from one time
  * instant to the next, such as the charge of a battery or the volume of a
  * reservoir; the enclosing UCBlock can put a term on these levels in its own
  * constraints [see get_storage_level()]. The base UnitBlock has none, and
  * this method returns 0: derived classes with storages must redefine it and
  * get_storage_level(). The number must be known right after deserialize(),
  * i.e., before the Variable are generated. */

 virtual Index get_number_storages( void ) const { return( 0 ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the array of level variables of the given storage
 /** This method returns a pointer to the array containing the level
  * variables of the given \p storage at all time instants. Being V the value
  * returned by this method, V[ t ] is the level \f$ v^{sl}_{t,k} \f$ of the
  * storage k at the end of time instant t, for each t in { 0 , ... ,
  * time_horizon - 1 }, an energy, or a volume of water for the reservoir
  * of a HydroUnitBlock (see \ref ucbm_conv_time); the level
  * before the horizon is given by the data of
  * the unit (possibly as equal to the final one).
  *
  * The default implementation returns nullptr, and so does any derived class
  * whose Variable have not been generated yet.
  *
  * @param storage The index of the storage whose level variables are
  *                desired, between 0 and get_number_storages() - 1. */

 virtual ColVariable * get_storage_level( Index storage ) {
  return( nullptr );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the number of identical copies of this UnitBlock
 /** The number of copies is the constraints weight of the Block, the
  * weight of its Objective being the same [see replicate()]. */

 double get_scale( void ) const { return( get_constraints_weight() ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the number of copies of the given generator
 /** The constraints weight of the given generator in this UnitBlock, i.e.,
  * the product of the constraints weights from the Block the generator is
  * in up to this UnitBlock, this one included [see
  * Block::get_constraints_weight()]: what the UCBlock multiplies the
  * constants of the generator by, as the Solver multiplies its Variable.
  * The default is get_scale(), for a UnitBlock whose generators are its
  * own; a :UnitBlock whose generators are in its sub-Block multiplies it by
  * the copies of the generator in the sub-Block. */

 virtual double get_copies( Index generator = 0 ) const {
  return( get_scale() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the upper bound of the design variable
 /** This method returns the upper bound of the design variable of this
  * UnitBlock when the unit is in design mode. The intended use is for
  * pre-computing fleet-level bounds on node injection in the embedding
  * UCBlock: the contribution of a generator of the unit to the node
  * injection at instant t is at most `get_scale() * get_design_ub() *
  * get_kappa() * max( 0 , get_max_power( t , g ) )` (and at least the same
  * product with the minimum of the minimum power and minus the fixed
  * consumption), see \ref ucbm_link_bounds.
  *
  * UnitBlock provides a default implementation returning 1 (which is
  * correct for blocks whose design variable is binary, like
  * ThermalUnitBlock). UnitBlocks that support a design upper bound
  * greater than 1 (IntermittentUnitBlock / BatteryUnitBlock via
  * MaxCapacityDesign) override it.
  *
  * @return The upper bound of the design variable (1 if no design is
  *         in use or the design is binary). */

 virtual double get_design_ub( void ) const { return( 1 ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// tells whether the unit is in design mode
 /** Returns true if the unit has a design (investment) Variable of its own,
  * whose cost is in its Objective. UnitBlock provides a default
  * implementation returning false, for the units that have no design. */

 virtual bool has_design( void ) const { return( false ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the constant kappa that multiplies the bounds of the unit
 /** The default is 1, for the UnitBlock that have no kappa. */

 virtual double get_kappa( void ) const { return( 1 ); }

/** @} ---------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling Solution
 * @{ */

 /// returns a Solution representing the current solution of this UnitBlock
 /** This method must construct and return a (pointer to a) Solution object
  * representing the current "solution state" of this UnitBlock. This may
  * either be a UnitBlockSolution or a further derived class containing more
  * specific solution information for derived :UnitBlock.
  *
  * The parameter for deciding which kind of Solution must be returned is a
  * single int value, coded bitwise:
  *
  * - bit 0 (& 1) means "store the power", which surely is the active one and
  *         also the reactive one if any of the generators of the unit
  *         produces it (the others will produce 0 reactive power)
  *
  * - bit 1 (& 2) means "store the commitment"
  *
  * - bit 2 (& 4) means "store the primary reserve"
  *
  * - bit 3 (& 8) means "store the secondary reserve"
  *
  * This value is to be found as:
  *
  * - if solc is not nullptr and it is a SimpleConfiguration< int >, then it
  *   is solc->f_value;
  *
  * - otherwise, if f_BlockConfig is not nullptr,
  *   f_BlockConfig->f_solution_Configuration is not nullptr and it is a
  *   SimpleConfiguration< int >, then it is
  *   f_BlockConfig->f_solution_Configuration->f_value;
  *
  * - otherwise, it is 15 (save everything).
  *
  * Note, however, that the UnitBlockSolution may not contain some of the
  * data that ws implies since it may just not be present in the :UnitBlock.
  * This is true for commitment, primary and secondary reserve that are
  * optional, but not for active power which is mandatory. */

 Solution * get_Solution( Configuration * solc = nullptr ,
                          bool emptys = true ) override;

/*--------------------------------------------------------------------------*/
 /// return the "appropriate" UnitBlockSolution
 /** Small virtual method that just returns an "empty" UnitBlockSolution
  * object. It is used by get_Solution(), with the idea that derived classes
  * can override it to make it return a :UnitBlockSolution better suited for
  * the specific :UnitBlock at hand. */

 virtual UnitBlockSolution * new_Solution( void ) const;

/** @} ---------------------------------------------------------------------*/
/*------------------------- Methods for R3 Blocks --------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for R3 Blocks
 *
 * The R3 Block that a UnitBlock produces is its copy, asked for by r3bc ==
 * nullptr: its physical representation, i.e., its data as they are now,
 * those changed after it was loaded included, without the abstract
 * representation, the BlockConfig and the Solver. The copy goes through the
 * netCDF group that serialize() writes, in memory [see copy_R3_Block()], so
 * that it is of the same class as the UnitBlock and that each :UnitBlock
 * gets it without a line of its own. Any other r3bc goes to Block.
 * @{ */

 /// returns the copy of the UnitBlock if r3bc == nullptr
 /** Returns the copy of this UnitBlock if \p r3bc == nullptr [see
  * copy_R3_Block()], that of Block::get_R3_Block() otherwise. */

 Block * get_R3_Block( Configuration * r3bc = nullptr ,
                       Block * base = nullptr ,
                       Block * father = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// writes in the UnitBlock the solution of its copy
 /** If \p r3bc == nullptr and \p R3B is of the same class as this
  * UnitBlock, i.e., it is its copy, writes in this the Solution that
  * \p R3B gives with \p solc [see copy_R3_solution()]; otherwise it is
  * Block::map_back_solution(). */

 void map_back_solution( Block * R3B , Configuration * r3bc = nullptr ,
                         Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// writes in the copy of the UnitBlock its solution
 /** As map_back_solution(), from this UnitBlock to its copy \p R3B. */

 void map_forward_solution( Block * R3B , Configuration * r3bc = nullptr ,
                            Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// maps a Modification of the UnitBlock to its copy
 /** If \p r3bc == nullptr and \p R3B is of the same class as this
  * UnitBlock, i.e., it is its copy, the change that \p mod says is made to
  * \p R3B [see copy_R3_Modification()]: a physical Modification of this
  * UnitBlock is mapped by calling on \p R3B the setter that has issued it,
  * with the data that this UnitBlock has now [see
  * map_forward_physical_Modification()], and that of a sub-Block by its
  * own map_forward_Modification() with the same sub-Block of \p R3B.
  * Otherwise it is Block::map_forward_Modification().
  *
  * The setter changes the abstract representation of \p R3B as well, hence
  * an abstract Modification of this UnitBlock, which comes with the
  * physical one, is not mapped, and false is returned. So is false for a
  * change made to the abstract representation alone, e.g., a Variable
  * fixed, which has no setter that can make it to \p R3B, and for a
  * physical Modification that the :UnitBlock does not map; true is returned
  * if all of \p mod is mapped. Since the data are read when the mapping is
  * done, it can be deferred, the last value of each datum being the one
  * that \p R3B gets. */

 bool map_forward_Modification( Block * R3B , c_p_Mod mod ,
                                Configuration * r3bc = nullptr ,
                                ModParam issuePMod = eNoBlck ,
                                ModParam issueAMod = eModBlck ) override;

/*--------------------------------------------------------------------------*/
 /// maps a Modification of a Block to its copy
 /** The map_forward_Modification() of the UnitBlock, of the NetworkBlock
  * and of the UCBlock, i.e., of \p block, whose copy is \p R3B [see
  * copy_R3_Block()]. If \p r3bc != nullptr or \p R3B is not of the same
  * class as \p block, it is Block::map_forward_Modification(). A
  * GroupModification is mapped one sub-Modification at a time, within a
  * GroupModification of \p R3B on each of the two channels; one of a
  * sub-Block of \p block by Block::map_forward_Modification(), which calls
  * that of the sub-Block with the same sub-Block of \p R3B; one of \p block
  * itself by \p own, called with \p mod and the two ModParam, which maps
  * the physical Modification of \p block and returns false for anything
  * else. True is returned if all of \p mod is mapped. */

 static bool copy_R3_Modification( Block * block , Block * R3B , c_p_Mod mod ,
                                   Configuration * r3bc ,
                                   ModParam issuePMod , ModParam issueAMod ,
                                   const std::function< bool( c_p_Mod ,
                                                              ModParam ,
                                                              ModParam ) > &
                                   own );

/*--------------------------------------------------------------------------*/
 /// maps a physical Modification that sets a vector of data to the copy
 /** \p mod having been issued by the setter of the vector \p data of a
  * Block, as a RngdMod for a Range or as a SbstMod for a Subset (its
  * classes), the setter is called on the copy, \p set_range or
  * \p set_subset being called with the values that \p data has now at the
  * indices of \p mod and with the Range or the Subset of \p mod. The
  * indices go up to \p size, at which the Range is cut; a \p data of one
  * element is that value at every index, and \p dflt is the value of the
  * indices beyond the end of \p data (if it is empty, or shorter than
  * \p size, because the datum has its default value). Returns false
  * if \p mod is neither a RngdMod nor a SbstMod, true otherwise. */

 template< class RngdMod , class SbstMod , class SetR , class SetS >
 static bool copy_R3_data( c_p_Mod mod , const std::vector< double > & data ,
                           Index size , double dflt , SetR && set_range ,
                           SetS && set_subset ) {
  const auto value = [ & ]( Index i ) {
   if( data.size() == 1 )  // the same value at every index
    return( data.front() );
   return( i < data.size() ? data[ i ] : dflt );
   };

  if( const auto tmod = dynamic_cast< const RngdMod * >( mod ) ) {
   const Range rng( tmod->rng().first ,
                    std::min( tmod->rng().second , size ) );
   if( rng.first >= rng.second )
    return( true );
   std::vector< double > values( rng.second - rng.first );
   for( Index i = rng.first ; i < rng.second ; ++i )
    values[ i - rng.first ] = value( i );
   set_range( MF_dbl_sp( values ) , rng );
   return( true );
   }

  if( const auto tmod = dynamic_cast< const SbstMod * >( mod ) ) {
   Subset nms( tmod->nms() );
   std::vector< double > values( nms.size() );
   for( Index h = 0 ; h < nms.size() ; ++h )
    values[ h ] = value( nms[ h ] );
   set_subset( MF_dbl_sp( values ) , std::move( nms ) );
   return( true );
   }

  return( false );
  }

/*--------------------------------------------------------------------------*/
 /// the copy of a Block through its netCDF group
 /** Writes \p block, with serialize( netCDF::NcGroup & ), in a group of a
  * netCDF file in memory [see NcMemFile in SMSnetCDF.h] and reads it back:
  * in \p base, which must be of the same class as \p block, if \p base !=
  * nullptr, in a new Block of that class with father \p father [see
  * Block::new_Block( netCDF::NcGroup , Block * )] otherwise. The copy is
  * returned, nullptr if the group cannot be read back. It serves the
  * get_R3_Block() of the UnitBlock, of the NetworkBlock and of the UCBlock,
  * and of any Block whose netCDF group holds all its data. */

 static Block * copy_R3_Block( const Block * block , Block * base ,
                               Block * father );

/*--------------------------------------------------------------------------*/
 /// writes in \p to the Solution of \p from
 /** Writes in \p to the Solution that \p from gives with \p solc [see
  * Block::get_Solution()], \p to being a copy of \p from or anything with
  * the same structure; throws std::invalid_argument if \p from gives no
  * Solution. */

 static void copy_R3_solution( Block * from , Block * to ,
                               Configuration * solc );

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SAVING THE UnitBlock -------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for printing & saving the UnitBlock
 * @{ */

 /// extends Block::serialize( netCDF::NcGroup )
 /** Extends Block::serialize( netCDF::NcGroup ) to the specific format of a
  * UnitBlock. See deserialize( const netCDF::NcGroup & ) for
  * details of the format of the created netCDF group. */

 void serialize( netCDF::NcGroup & group ) const override;

/** @} ---------------------------------------------------------------------*/
/*---------------- METHODS FOR MODIFYING THE UnitBlock ---------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for modifying the UnitBlock
 * @{ */

 /// sets the time horizon method
 /** This method can be called *before* that deserialize() is called to
  * provide the UnitBlock with the time horizon. This allows the information
  * not to be duplicated in the netCDF group that describes the unit, since
  * usually (but not necessarily) a UnitBlock is deserialized inside a
  * UCBlock, and all units have the same time horizon, that can therefore be
  * read once and for all by the father UCBlock.
  *
  * If this method is *not* called, which means that f_time_horizon is at its
  * initial value of 0 (not initialized), then when deserialize() is called
  * the information has to be available by other means, i.e.:
  *
  * (i)  If there is no dimension TimeHorizon in netCDF input, then the
  *      UnitBlock must have a father, which must be a UCBlock: the
  *      time horizon is then taken to be that of the father. If the
  *      UnitBlock does not have a father (or it is not a UCBlock), then
  *      exception is thrown.
  *
  * (ii) If the dimension TimeHorizon is present in the netCDF input of
  *      UnitBlock, the value provided there is used with no check that
  *      the UnitBlock has a father at all, that the father is a UCBlock,
  *      or that the two time horizon agree.
  *
  * If this method *is* called, which has to happen before that deserialize()
  * is called, and f_time_horizon is set at a value != 0, then if the
  * dimension TimeHorizon is present in netCDF input, then the two values must
  * agree. If the dimension TimeHorizon is not present, then the value set by
  * this method is used. Note that, of course, the data in the netCDF file (if
  * the unit has any data induced over the time horizon) has to agree with the
  * value set by this method.
  *
  * If this method is called *after* that deserialize() is called, this is
  * taken to mean that the UnitBlock is being "reset", and that
  * immediately after deserialize() will be called again. The same rules as
  * above are to be followed for that subsequent call to deserialize(). */

 void set_time_horizon( Index t ) { f_time_horizon = t; }

/*--------------------------------------------------------------------------*/
 /// sets which reserve variables should be there
 /** This method can be called *after* that deserialize() and before
  * generate_abstract_variables() and generate_abstract_constraints(). This
  * is called to provide the UnitBlock with information about which of the
  * possible reserve variables the enclosing UCBlock (if any) requires, and
  * therfore should actually be created. This is because the reason for
  * these variables existing is that there be constraints about the total
  * amount of available reserve (of some type), which is something that the
  * enclosing UCBlock (if any) knows about but the UnitBlock cannot possibly
  * know unless it is informed by calling this method.
  *
  * The \p what parameter is a bitwise value that allows to specify which
  * reserve variables (and, of course, the corresponding constraints) the
  * UnitBlock should define:
  *
  * - bit 0 (& 1): define primary spinning reserve variables
  *
  * - bit 1 (& 2): define secondary spinning reserve variables
  *
  * - bit 2 (& 4): define inertia reserve variables
  *
  * If the method is not called, 0 (no reserve variables) is assumed. Note
  * that calling this method will not guarantee that the variables will be
  * there, since some units do not provide reserve of some type; hence, the
  * method says "do define the variables if you can". */

 virtual void set_reserve_vars( unsigned char what = 0 ) {
  reserve_vars = what;
  }

/*--------------------------------------------------------------------------*/
 /// sets whether or not reactive power variables should be there
 /** This method can be called *after* that deserialize() and before
  * generate_abstract_variables() and generate_abstract_constraints(). This
  * is called to provide the UnitBlock with information about whether or not
  * the enclosing UCBlock (if any) requires reactive power variables to be
  * defined. This is because the reason for these variables existing is that
  * the interconnection network has a treatment for both active and reactive
  * power, which is something that the enclosing UCBlock (if any) knows about
  * but the UnitBlock cannot possibly know unless it is informed by calling
  * this method.
  *
  * If the method is not called, false (no reactive power variables) is
  * assumed. Note that calling this method will not guarantee that the
  * variables will be there, since some units do not provide reactive power;
  * hence, the method says "do define the variables if you can". */

 virtual void set_reactive_power( bool reactive = false ) {
  f_reactive_power = reactive;
  }

/*--------------------------------------------------------------------------*/
 /// sets the number of identical copies of this UnitBlock
 /** Some situations may require the presence of multiple identical units. By
  * identical units we mean units that represent the exactly same mathematical
  * model: they have the same type, data, variables, constraints, etc. In
  * short, these are units that are equivalent in every aspect. An immediate
  * way of considering multiple identical units could be simply to have
  * multiple instances of the same unit. In particular cases, however, it may
  * be possible to have a compact and computational efficient representation
  * of this set of identical units. One of these cases occurs when all units
  * behave exactly as each other, as if they were synchronized and performing
  * the same tasks simultaneously. This case is implemented by giving the
  * UnitBlock \p k copies, i.e., setting both its weights to \p k [see
  * set_weight() and Block::set_weight()].
  *
  * A replicated UnitBlock must be interpreted as follows. The Variable of
  * the UnitBlock (active and reactive power, commitment, primary and
  * secondary spinning reserves, storage levels) represent what happens to
  * one copy of the unit, independently of the number of copies
  * \f$ \sigma \f$. For
  * instance, if \f$ p^{ac}_{t,g} \f$ is the value of the Variable
  * representing the active power produced by generator g at time t (see
  * get_active_power()), then the g-th generator of this UnitBlock is to be
  * interpreted as producing \f$ \sigma p^{ac}_{t,g} \f$ at time t: the
  * number of copies does not affect the values of the Variable, and it is
  * the constraints weight that multiplies their coefficients in the
  * Constraint outside of the UnitBlock, which a Solver applies (see
  * Block::set_constraints_weight()), as in all the linking constraints of
  * the UCBlock (see UCBlock::generate_abstract_constraints()), whose rows hold
  * the coefficients of one copy. The same holds for the
  * reserves and the storage levels. The commitment variables keep their
  * values in \f$ \{ 0 , 1 \} \f$, since they indicate whether each
  * generator of the unit (that is, all its copies) is committed, while
  * their terms in the linking constraints (the fixed consumption and the
  * inertia) are multiplied by \f$ \sigma \f$ as the others.
  *
  * The Objective of the UnitBlock is that of one copy as well, say
  * \f$ \sum_{ t , g } b_{t,g} p^{ac}_{t,g} \f$, with \f$ b_{t,g} \f$ the
  * cost of one unit of power of generator g at time t: it is the weight of
  * the Objective, \f$ \sigma \f$, by which a Solver of a Block that
  * contains the UnitBlock multiplies it (see Block::set_objective_weight()),
  * while a Solver attached to the UnitBlock itself solves one copy.
  *
  * The number of copies is how an investment in a number of identical
  * copies of a unit is represented (see \ref ucbm_cap). Let \f$ Z \f$ be the
  * feasible set of one copy, \f$ f^1( z ) \f$ its cost and \f$ g^1( z ) \f$
  * the vector of its contributions to the linking constraints of the enclosing
  * UCBlock (node injection, reserve, inertia and pollutant rows). Since the
  * copies share the same Variable, the UnitBlock contributes
  * \f$ \sigma f^1( z ) \f$ to the objective and \f$ \sigma g^1( z ) \f$ to
  * the linking rows. When these rows are relaxed with multipliers
  * \f$ y \f$ (see \ref ucbm_dual), the contribution of the unit to the
  * dual function is
  * \f[
  *   \sigma \min_{ z \in Z } \bigl\{ f^1( z ) + y^\top g^1( z ) \bigr\}
  *   \; ,
  * \f]
  * which is the sum of the contributions of \f$ \sigma \f$ separate
  * copies whenever \f$ \sigma \f$ is integer; the optimal value of the
  * dual is therefore a supremum of functions affine in \f$ \sigma \f$, hence
  * convex in \f$ \sigma \f$, and \f$ f^1( \bar z ) + \bar y^\top
  * g^1( \bar z ) \f$, computed at an optimal multiplier \f$ \bar y \f$
  * and at a minimizer \f$ \bar z \f$ of the problem above for
  * \f$ y = \bar y \f$, is a subgradient of the optimal value with respect
  * to \f$ \sigma \f$ (the minimum attained at \f$ \bar y \f$ being the
  * derivative of the affine function that is active at \f$ \sigma \f$).
  * Such a \f$ \bar z \f$ is what a Solver of the convex problem gives:
  * for a continuous relaxation (a linear program), the primal solution of
  * the unit at an optimal pair minimizes the Lagrangian of the unit at
  * \f$ \bar y \f$ over the relaxed feasible set, by complementary
  * slackness; for a LagrangianDualSolver, the primal solution is a convex
  * combination of minimizers found at the optimal multipliers, which is
  * itself a minimizer over the convex hull of \f$ Z \f$ when \f$ f^1 \f$
  * is convex and \f$ g^1 \f$ affine. For fractional \f$ \sigma \f$ the
  * model is the continuous relaxation of the number of copies; for the
  * problem with integer commitments it is a restriction, since all the
  * copies take the same decisions at every instant.
  *
  * Any UnitBlock can be replicated; replicate( k ) is set_weight( k ),
  * under the name that the methods factory registers for each :UnitBlock as
  * "<classname>::replicate" [see UCBlock::replicate()]. The BlockWeightMod
  * is issued according to \p issuePMod, the weights being data of the
  * Block, and \p issueAMod is not used, nothing of the abstract
  * representation of the UnitBlock changing. */

 void replicate( double k , c_ModParam issuePMod = eNoBlck ,
                 c_ModParam issueAMod = eNoBlck ) {
  set_weight( k , issuePMod );
  }

/*--------------------------------------------------------------------------*/
 /// sets both the weights of this UnitBlock, i.e., its number of copies
 /** As Block::set_weight(), and then, if the constraints weight has
  * changed, it tells the UCBlock among the ancestors of this UnitBlock, if
  * any [see UCBlock::weight_changed()], whether or not a Modification is
  * issued, since the right-hand sides and the bounds that the UCBlock
  * derives from the number of copies have to follow it even if no Solver is
  * listening. The number of copies is to be changed by this method (or
  * replicate()): changing the constraints weight alone [see
  * Block::set_constraints_weight()] is not a number of copies, and the
  * UCBlock is not told of it. */

 void set_weight( double k , c_ModParam issueMod = eModBlck ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the linearization coefficient of the kappa-parametrized objective
 /** When the investment in this UnitBlock is represented by its capacity
  * multiplier \f$ \kappa \f$ (rather than by its number of copies), and the
  * unit is not in design mode, \f$ \kappa \f$ multiplies the data
  * \f$ b^1_r \f$ in the finite side \f$ \kappa b^1_r \f$ of a set
  * \f$ \mathcal{R}_\kappa \f$ of the UnitBlock's own Constraints (in a
  * BatteryUnitBlock with binary variables it also multiplies them in two
  * rows, see BatteryUnitBlock::get_kappa_linearization()). If the
  * problem is solved as a convex one, the dual value \f$ \bar y_r \f$ of
  * each row (with the convention of RowConstraint, minus the derivative of
  * the optimal value with respect to its active side) gives the
  * subgradient
  * \f[
  *   - \sum_{ r \in \mathcal{R}_\kappa } \bar y_r \, b^1_r
  * \f]
  * of the optimal value with respect to \f$ \kappa \f$ (see
  * \ref ucbm_cap_sens), the side of a two-sided row being the one that
  * its dual value says is active. This method computes it from the current
  * (dual) solution of this UnitBlock, so that it can be used as the
  * linearization coefficient of the value function with respect to the
  * Variable associated with the kappa of this UnitBlock. In design mode
  * \f$ \kappa \f$ is instead a coefficient of the design variable, which
  * this formula does not cover, and the derived classes throw; they also
  * say which rows they sum over.
  *
  * Since not every UnitBlock supports the notion of kappa, this method has no
  * meaningful default: UnitBlocks whose investment is represented by kappa
  * (IntermittentUnitBlock, BatteryUnitBlock) override it; the default throws.
  *
  * @return The derivative of the optimal objective value of this UnitBlock
  *         with respect to its kappa constant. */

 virtual double get_kappa_linearization( void ) const {
  throw( std::logic_error( "UnitBlock::get_kappa_linearization: kappa is not "
                           "supported by this UnitBlock" ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------ METHODS FOR INITIALIZING THE UnitBlock ----------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the data of the UnitBlock
 * @{ */

 /// loading a UnitBlock from a stream is not implemented: it throws

 void load( std::istream & input , char frmt = 0 ) override {
  throw( std::logic_error( "UnitBlock::load() not implemented yet" ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED TYPES OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 using MAdouble = boost::multi_array< double , 2 >;  ///< matrix of data
 using MAdouble_ext = MAdouble::extent_gen;  ///< extents of a MAdouble

 using MACV = boost::multi_array< ColVariable , 2 >;  ///< matrix of Variable
 using MACV_ext = MAdouble::extent_gen;  ///< extents of a MACV

 using MABC = boost::multi_array< BoxConstraint , 2 >;  ///< matrix of bounds
 using MABC_ext = MAdouble::extent_gen;  ///< extents of a MABC

 using MAFRC = boost::multi_array< FRowConstraint , 2 >;  ///< matrix of rows
 using MAFRC_ext = MAdouble::extent_gen;  ///< extents of a MAFRC

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED METHODS OF THE CLASS ---------------------*/
/*--------------------------------------------------------------------------*/

 /// issues a physical Modification of the UnitBlock
 /** Issues the physical Modification \p mod, a UnitBlockMod, on the channel
  * of \p issuePMod if anyone reads it [see Observer::issue_pmod()].
  * Otherwise, if \p mod changes the power range of the unit [see
  * UnitBlockMod::changes_power_range()], it is passed to the father alone,
  * which derives data from that range (the bounds of the node injections
  * of a UCBlock, see
  * UCBlock::add_Modification()) and has to keep them in step even if no
  * Solver is listening, the Modification going no further [see
  * Block::add_Modification()]. */

 void issue_unit_mod( sp_Mod mod , ModParam issuePMod );

 /// maps a physical Modification of this UnitBlock to its copy
 /** Called by map_forward_Modification() with a Modification \p mod of
  * this UnitBlock and its copy \p R3B, of the same class: if \p mod is a
  * physical Modification that the class maps, the setter that has issued
  * it is called on \p R3B with the data that this UnitBlock has now, and
  * with \p issuePMod and \p issueAMod, and true is returned; false is
  * returned otherwise. The base class maps nothing; each :UnitBlock maps
  * the types of its own UnitBlockMod and passes the others to its base
  * class. */

 virtual bool map_forward_physical_Modification(
                                  [[maybe_unused]] UnitBlock * R3B ,
                                  [[maybe_unused]] c_p_Mod mod ,
                                  [[maybe_unused]] ModParam issuePMod ,
                                  [[maybe_unused]] ModParam issueAMod ) {
  return( false );
  }

 /// sorts the indices of a Subset given unordered, with their values
 /** The values in \p values, one for each index of \p subset, are copied
  * in the new order in \p sorted, and \p values is set to view it. The
  * sort is stable, so that an index given more than once takes its last
  * value, as it would unsorted. */

 static void sort_by_index( Subset & subset , MF_dbl_sp & values ,
                            std::vector< double > & sorted );

 /// true if the elements of \p vec at the indices of \p subset are the
 /// \p values, in this order
 template< typename T >
 static bool identical( const std::vector< T > & vec , const Subset & subset ,
                        std::span< const T > values ) {
  for( Index h = 0 ; h < subset.size() ; ++h )
   if( vec[ subset[ h ] ] != values[ h ] )
    return( false );
  return( true );
  }

 /// sets the elements of \p vec at the indices of \p subset to the
 /// \p values, in this order
 template< typename T >
 static void assign( std::vector< T > & vec , const Subset & subset ,
                     std::span< const T > values ) {
  for( Index h = 0 ; h < subset.size() ; ++h )
   vec[ subset[ h ] ] = values[ h ];
  }

 /// deserializes the time horizon from a netCDF group
 void deserialize_time_horizon( const netCDF::NcGroup & group );

 /// deserializes the change intervals vector from a netCDF group
 void deserialize_change_intervals( const netCDF::NcGroup & group );

 /// deserializes the outputs of the generators from a netCDF group
 void deserialize_outputs( const netCDF::NcGroup & group );

 /// serializes the outputs of the generators to a netCDF group
 void serialize_outputs( netCDF::NcGroup & group ) const;

 /// states that the Variable of the UnitBlock have been generated
 void set_variables_generated( void ) { AR |= HasVar; }

 /// states that the Constraint of the UnitBlock have been generated
 void set_constraints_generated( void ) { AR |= HasCst; }

 /// states that the Objective of the UnitBlock has been generated
 void set_objective_generated( void ) { AR |= HasObj; }

 /// indicates whether the Variable of the UnitBlock have been generated
 bool variables_generated( void ) const { return( AR & HasVar ); }

 /// indicates whether the Constraint of the UnitBlock have been generated
 bool constraints_generated( void ) const { return( AR & HasCst ); }

 /// indicates whether the Objective of the UnitBlock has been generated
 bool objective_generated( void ) const { return( AR & HasObj ); }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 /// the time horizon of the problem
 Index f_time_horizon;

 /// the number of intervals
 Index f_number_intervals;

 /// the vector of change intervals
 std::vector< std::size_t > v_change_intervals;

 /// the number of outputs of each generator, 0 for the default one
 Index f_number_outputs = 0;

 /// the generators over which the carriers of the outputs are given
 /** 1 if they are the same for all the generators, 0 if there are none. */
 Index f_output_generators = 0;

 /// the carrier of each output, [ output generators ][ outputs ]
 /** Flattened, empty for the only output kElectricity. */
 std::vector< std::string > v_output_carrier;

 /// the efficiency of each output, [ 1 or time horizon ]
 /// [ 1 or generators ][ outputs ]
 boost::multi_array< double , 3 > v_output_efficiency;

 /// bit-wise coded: which reserve variables generate
 unsigned char reserve_vars;

 /// bool: whether or not define reactive power variables
 bool f_reactive_power;

 ///< bit-wise coded: what abstract is there
 unsigned char AR;  ///< bit-wise coded: what abstract is there

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 static constexpr unsigned char HasVar = 16;
 ///< 5th bit of AR == 1 if the Variables have been constructed

 static constexpr unsigned char HasCst = 32;
 ///< 6th bit of AR == 1 if the Constraints have been constructed

 static constexpr unsigned char HasObj = 64;
 ///< 7th bit of AR == 1 if the Objective has been constructed

 SMSpp_insert_in_factory_h;  ///< registration in the factory

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/



};  // end( class( UnitBlock ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS UnitBlockMod ----------------------------*/
/*--------------------------------------------------------------------------*/

/// derived class from Modification for modifications to a UnitBlock
class UnitBlockMod : public Modification {

public:

 /// public enum for the types of UnitBlockMod
 enum UB_mod_type {
  eUBModLastParam = 0 ///< first allowed parameter value for derived classes
                  /**< Convenience value to easily allow derived classes to
                   * extend the set of types of UnitBlockMod. */
 };

 /// what a Modification of the given type changes
 /** What a Modification of the given type changes of the model [see
  * Modification::ModConcern], which is what changes() says and what the
  * methods that issue it ask before issuing it [see Observer::issue_pmod()].
  * When it is not known for sure that a datum only enters the sides of the
  * Constraint, its change is said to be one of the Constraint. */

 static ModConcern changes_of( int ) {
  return( eModPhys | eEffAny );
  }

 /// whether the Modification changes the power range of the unit
 /** Whether the Modification changes a datum of the range of the active
  * power that the unit injects at its nodes, i.e., the minimum and maximum
  * power, the fixed consumption, the kappa or the upper bound of the design
  * [see get_design_ub()], from which the embedding UCBlock computes the
  * bounds of the node injections [see UCBlock::set_node_injection_bounds()]
  * (the number of copies is told to the UCBlock otherwise, see
  * set_weight()). The base class has no such type; each derived class that
  * has a setter of one of these data says it of the type of that setter. */

 [[nodiscard]] virtual bool changes_power_range( void ) const {
  return( false );
  }

 /// constructor, takes the UnitBlock and the type
 UnitBlockMod( UnitBlock * const fblock, const int type )
  : Modification( changes_of( type ) ) ,
    f_Block( fblock ), f_type( type ) {}

 /// destructor, default version
 virtual ~UnitBlockMod() override = default;

 /// returns the Block to which the Modification refers
 Block * get_Block( void ) const override { return( f_Block ); }

 /// accessor to the type of modification
 int type( void ) const { return( f_type ); }

 protected:

 /// prints the UnitBlockMod
 void print( std::ostream & output ) const override {
  output << "UnitBlockMod[" << this << "]: ";
 }

 /// pointer to the Block to which the Modification refers
 UnitBlock * f_Block{};

 int f_type;  ///< type of modification

};  // end( class( UnitBlockMod ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS UnitBlockSolution --------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a Solution of a UnitBlock
/** The UnitBlockSolution class, derived from Solution, represents a solution
 * of a "generic" UnitBlock, i.e., the values of
 *
 * - active [and possibly reactive] power variables;
 *
 * - [possibly] commitment variables;
 *
 * - [possibly] primary spinning reserve variables;
 *
 * - [possibly] secondary spinning reserve variables
 *
 * for every generator of the unit. UnitBlockSolution is not thought to be
 * "final", since :UnitBlock may want to define and handle their derived
 * :UnitBlockSolution to store unit-specific solution information. */

class UnitBlockSolution : public Solution {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*------------------------------- FRIENDS ----------------------------------*/

 using Index = Block::Index;  ///< "import" Index

/*------------------------------- FRIENDS ----------------------------------*/

 friend UnitBlock;  ///< make UnitBlock friend

/*------------- CONSTRUCTING AND DESTRUCTING UnitBlockSolution -------------*/

 explicit UnitBlockSolution( void ) : f_time_horizon( 0 ) ,
  f_number_generators( 0 ) {}  /// constructor, it has nothing to do

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void deserialize( const netCDF::NcGroup & group ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ~UnitBlockSolution() override = default;
 ///< destructor: it is virtual, and empty

/*---------- METHODS DESCRIBING THE BEHAVIOR OF A UnitBlockSolution --------*/

 /// reads the solution of the UnitBlock \p block into this Solution
 void read( const Block * block ) override;

 /// writes this Solution into the UnitBlock \p block
 void write( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// serialize a UnitBlockSolution into a netCDF::NcGroup
 /** Serialize a UnitBlockSolution into a netCDF::NcGroup, with the following
  * format:
  *
  * - The dimension "TimeHorizon" containing the number of time steps in the
  *   problem. It is mandatory.
  *
  * - The dimension "NumberGenerators" containing the number of generators
  *   in the unit; the dimension is optional, if it is missing then 1 (one)
  *   generator is assumed.
  *
  * - The variable "ActivePower", of type netCDF::NcDouble. If
  *   "NumberGenerators" is defined then it is indexed both over the
  *   dimensions "NumberGenerators" and "TimeHorizon", otherwise only
  *   over the dimension "TimeHorizon". ActivePower[ i , t ] is assumed to
  *   contain the optimal active power for generator i at the time t. The
  *   variable is optional.
  *
  * - The variable "ReactivePower", of type netCDF::NcDouble. If
  *   "NumberGenerators" is defined then it is indexed both over the
  *   dimensions "NumberGenerators" and "TimeHorizon", otherwise only
  *   over the dimension "TimeHorizon". ReactivePower[ i , t ] is assumed to
  *   contain the optimal active power for generator i at the time t. The
  *   variable is optional: it is in principle there if "ActivePower" is
  *   defined, but only if at least one of the generators of the unit
  *   actually produces it (if only a subset of the generators do, the
  *   variable is still defined for all of ones and will be filled with
  *   zeros for those who do not).
  *
  * - The variable "Commitment", of type netCDF::NcDouble (note that
  *   commitment variables are generally integer valued, in fact binary,
  *   but one may want to save the values of continuous relaxations).
  *   If "NumberGenerators" is defined then it is indexed both over the
  *   dimensions "NumberGenerators" and "TimeHorizon", otherwise only
  *   over the dimension "TimeHorizon". Commitment[ i , t ] is assumed to
  *   contain the optimal active power for generator i at the time t. The
  *   variable is optional.
  *
  * - The variable "PrimaryReserve", of type netCDF::NcDouble. If
  *   "NumberGenerators" is defined then it is indexed both over the
  *   dimensions "NumberGenerators" and "TimeHorizon", otherwise only
  *   over the dimension "TimeHorizon". PrimaryReserve[ i , t ] is assumed
  *   to contain the optimal active power for generator i at the time t. The
  *   variable is optional.
  *
  * - The variable "SecondaryReserve", of type netCDF::NcDouble. If
  *   "NumberGenerators" is defined then it is indexed both over the
  *   dimensions "NumberGenerators" and "TimeHorizon", otherwise only
  *   over the dimension "TimeHorizon". SecondaryReserve[ i , t ] is assumed
  *   to contain the optimal active power for generator i at the time t. The
  *   variable is optional.
  *
  * deserialize() also takes each of these variables as a scalar, which
  * gives the same value to every generator and time. */

 void serialize( netCDF::NcGroup & group ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// returns a copy of this Solution with all values times \p factor
 UnitBlockSolution * scale( double factor ) const override;

 /// adds \p multiplier times \p solution to this Solution
 void sum( const Solution * solution , double multiplier ) override;

/*----------- METHODS FOR READING AND WRITING THE SOLUTION -----------------*/
/** @name Reading and writing the solution
 *
 * The parts of the solution this UnitBlockSolution saves, each of which is
 * empty if it does not save it [see UnitBlock::get_Solution()]. The setters
 * are what a Solver fills the Solution with directly out of its own data
 * structures, rather than writing the solution in the Variable of the
 * UnitBlock and having it read back from there, which requires the Variable
 * to exist at all.
 *  @{ */

 /// returns the active power saved in this UnitBlockSolution

 [[nodiscard]] const boost::multi_array< double , 2 > & get_active_power(
  void ) const { return( v_active_power ); }

 /// returns the reactive power saved in this UnitBlockSolution

 [[nodiscard]] const boost::multi_array< double , 2 > & get_reactive_power(
  void ) const { return( v_reactive_power ); }

 /// returns the commitment saved in this UnitBlockSolution

 [[nodiscard]] const boost::multi_array< double , 2 > & get_commitment(
  void ) const { return( v_commitment ); }

 /// returns the primary spinning reserve saved in this UnitBlockSolution

 [[nodiscard]] const boost::multi_array< double , 2 > &
  get_primary_spinning_reserve( void ) const {
  return( v_primary_reserve );
  }

 /// returns the secondary spinning reserve saved in this UnitBlockSolution

 [[nodiscard]] const boost::multi_array< double , 2 > &
  get_secondary_spinning_reserve( void ) const {
  return( v_secondary_reserve );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the number of generators and the time horizon of the solution
 /** Sets the size of the solution, which the setters below must agree with;
  * it is what read() takes from the UnitBlock. */

 void set_dimensions( Index number_generators , Index time_horizon ) {
  f_number_generators = number_generators;
  f_time_horizon = time_horizon;
  }

 /// sets the active power saved in this UnitBlockSolution

 void set_active_power( boost::multi_array< double , 2 > && ap ) {
  v_active_power.resize( boost::extents[ ap.shape()[ 0 ] ]
                                  [ ap.shape()[ 1 ] ] );
  v_active_power = ap;
  }

 /// sets the reactive power saved in this UnitBlockSolution

 void set_reactive_power( boost::multi_array< double , 2 > && rp ) {
  v_reactive_power.resize( boost::extents[ rp.shape()[ 0 ] ]
                                  [ rp.shape()[ 1 ] ] );
  v_reactive_power = rp;
  }

 /// sets the commitment saved in this UnitBlockSolution

 void set_commitment( boost::multi_array< double , 2 > && cm ) {
  v_commitment.resize( boost::extents[ cm.shape()[ 0 ] ]
                                  [ cm.shape()[ 1 ] ] );
  v_commitment = cm;
  }

 /// sets the primary spinning reserve saved in this UnitBlockSolution

 void set_primary_spinning_reserve( boost::multi_array< double , 2 > && pr ) {
  v_primary_reserve.resize( boost::extents[ pr.shape()[ 0 ] ]
                                  [ pr.shape()[ 1 ] ] );
  v_primary_reserve = pr;
  }

 /// sets the secondary spinning reserve saved in this UnitBlockSolution

 void set_secondary_spinning_reserve( boost::multi_array< double , 2 > && sr )
 {
  v_secondary_reserve.resize( boost::extents[ sr.shape()[ 0 ] ]
                                  [ sr.shape()[ 1 ] ] );
  v_secondary_reserve = sr;
  }

/** @} ---------------------------------------------------------------------*/

 /// returns a copy (an empty one if \p empty) of this Solution
 UnitBlockSolution * clone( bool empty = false ) const override;

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 /// prints the UnitBlockSolution
 void print( std::ostream &output ) const override {
  output << "UnitBlockSolution [" << this << "]: " << std::endl;
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// do the heavy lifting of cloning a non-empty UnitBlockSolution
 /** This method does the actually copying of the fields for an already
  * existing :UnitBlockSolution; this is provided to make life easier to
  * the clone() of derived classes. */

 void guts_of_clone( UnitBlockSolution * sol ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// do the heavy lifting of scaling a non-empty UnitBlockSolution
 /** This method does the actually scaling of the fields for an already
  * existing :UnitBlockSolution; this is provided to make life easier to
  * the scale() of derived classes. */

 void guts_of_scale( UnitBlockSolution * sol , double factor ) const;

/*-------------------------- PROTECTED FIELDS ------------------------------*/

 Index f_time_horizon;            ///< the time horizon
 Index f_number_generators;       ///< the number of generators

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/

 private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/

 boost::multi_array< double , 2 > v_active_power;
 ///< v_active_power[ i ][ t ] = active power of generator i at time t

 boost::multi_array< double , 2 > v_reactive_power;
 ///< v_reactive_power[ i ][ t ] = reactive power of generator i at time t

 boost::multi_array< double , 2 > v_commitment;
 ///< v_commitment[ i ][ t ] = commitment of generator i at time t

 boost::multi_array< double , 2 > v_primary_reserve;
 ///< v_primary_reserve[ i ][ t ] = primary reserve of generator i at time t

 boost::multi_array< double , 2 > v_secondary_reserve;
 ///< v_secondary_reserve[ i ][ t ] = secondary reserve of generator i at
 ///< time t

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;  ///< registration in the factory

/*--------------------------------------------------------------------------*/

 };  // end( class( UnitBlockSolution ) )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif /* __UnitBlock */

/*--------------------------------------------------------------------------*/
/*------------------------ End File UnitBlock.h ----------------------------*/
/*--------------------------------------------------------------------------*/
