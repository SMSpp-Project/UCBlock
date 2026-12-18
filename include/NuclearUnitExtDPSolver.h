/*--------------------------------------------------------------------------*/
/*--------------------- File NuclearUnitExtDPSolver.h ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the NuclearUnitExtDPSolver class, a Solver of the
 * single-unit commitment problem of a NuclearUnitBlock (i.e., of a thermal
 * unit subject to the rules on the modulation of its output) by the dynamic
 * program of ThermalUnitExtDPSolver, whose states carry the labels of
 * NuclearUnitRules that enforce those rules (cf. NuclearUnitRules.h for the
 * model, the labels and the exactness).
 *
 * The states are bounded as in ThermalUnitExtDPSolver, by the completion
 * bound that depends on the run-length and by the cost-to-go of the
 * relaxation with the ramps, which for the labels of a NuclearUnitBlock is
 * also computed per label, keeping the rules [see intWCtg].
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

#ifndef __NuclearUnitExtDPSolver
 #define __NuclearUnitExtDPSolver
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
/*--------------------- CLASS NuclearUnitExtDPSolver -----------------------*/
/*--------------------------------------------------------------------------*/
/// dynamic programming Solver of a NuclearUnitBlock over the run-lengths
/** The NuclearUnitExtDPSolver is the ThermalUnitExtDPSolver whose states are
 * labeled by the mode, the lockout, the band and the counters of the day and
 * of the week of the unit [see NuclearUnitRules], bounded as the file
 * comment says. */

class NuclearUnitExtDPSolver :
 public NuclearUnitRules< ThermalUnitExtDPSolver >
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 NuclearUnitExtDPSolver( void ) {}

 ~NuclearUnitExtDPSolver() override = default;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( NuclearUnitExtDPSolver ) )

/*--------------------------------------------------------------------------*/

};  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* NuclearUnitExtDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File NuclearUnitExtDPSolver.h --------------------*/
/*--------------------------------------------------------------------------*/
