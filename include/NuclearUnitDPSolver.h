/*--------------------------------------------------------------------------*/
/*----------------------- File NuclearUnitDPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the NuclearUnitDPSolver class, a Solver of the
 * single-unit commitment problem of a NuclearUnitBlock (i.e., of a thermal
 * unit subject to the rules on the modulation of its output) by the dynamic
 * program of ThermalUnitDPSolver over the on-intervals of the unit, whose
 * states carry the labels of NuclearUnitRules that enforce those rules (cf.
 * NuclearUnitRules.h for the model, the labels and the exactness).
 *
 * It is another algorithm on the same rules as NuclearUnitExtDPSolver,
 * whose labels, moves and fixings it shares [see NuclearUnitRules]: the
 * two reach the optimum by different dynamic programs, and therefore each
 * checks the other, as both check the rows of NuclearUnitBlock.
 *
 * The graph of ThermalUnitDPSolver has then one off node per instant and
 * off label, and one on node per instant, label and range of the start-up
 * power that a start-up reaches, and each on node prices the runs that
 * start at it by the labelled economic dispatch, which carries the
 * on-states of the run with their labels [see ThermalUnitDPSolver]. The
 * value is that of NuclearUnitExtDPSolver, i.e., the optimal value of the
 * rows of NuclearUnitBlock for costs of the rules of any sign, save a
 * negative cost of a deep decrease counted at every instant
 * (DeepDecreaseCount 0, or \f$ L^M = 1 \f$) in the formulations whose
 * rows (31) bound \f$ \delta_t \f$ only from below
 * [see NuclearUnitBlock::check_rule_costs()]. An on node dominated by
 * another one of the same instant is not expanded, and the search by the
 * bounds of intBoundPrune, which are valid under the rules, is available
 * as for a thermal unit [see ThermalUnitDPSolver].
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

#ifndef __NuclearUnitDPSolver
 #define __NuclearUnitDPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "NuclearUnitRules.h"

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS NuclearUnitDPSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/// dynamic programming Solver of a NuclearUnitBlock over its on-intervals
/** The NuclearUnitDPSolver is the ThermalUnitDPSolver whose states are
 * labeled by the mode, the lockout, the band and the counters of the day and
 * of the week of the unit [see NuclearUnitRules]; its parameters are those of
 * ThermalUnitDPSolver (cf. the file comment). */

class NuclearUnitDPSolver : public NuclearUnitRules< ThermalUnitDPSolver >
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 NuclearUnitDPSolver( void ) {}

 ~NuclearUnitDPSolver() override = default;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( NuclearUnitDPSolver ) )

/*--------------------------------------------------------------------------*/

};  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* NuclearUnitDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File NuclearUnitDPSolver.h ----------------------*/
/*--------------------------------------------------------------------------*/
