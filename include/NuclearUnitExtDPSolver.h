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
 * The bounding of ThermalUnitExtDPSolver is refined by completion_bound(),
 * which strengthens \f$ L_t \f$ by the cost-to-go of a relaxation of the
 * rules, computed backwards on a grid of \f$ G \f$ cells \f$ C_1 , \ldots ,
 * C_G \f$ of the output. The relaxation keeps the mode \f$ \mathrm{st} \f$
 * with its lockout and the counter \f$ n^M \f$, merges \f$ \mathrm{up} \f$ and
 * \f$ \mathrm{dn} \f$ into one mode whose steps move within \f$ [ -\Delta^-_t
 * , \Delta^+_t ] \f$ for any number of steps, and drops the bands, the other
 * counters, the costs of the steps and of the deep decreases (not negative),
 * the minimum up and down times and the fixings; an instant on in \f$ C_c \f$
 * costs at least \f$ \min_{ p \in C_c } \bigl( f_t( p ) + g_t( p , \min\{ p -
 * P^{mn}_t , P^{mx}_t - p \} ) \bigr) \f$, and a move from \f$ C_c \f$ with
 * window \f$ [ -\omega^- , \omega^+ ] \f$ may land in any cell that meets \f$
 * [ \min C_c - \omega^- , \sup C_c + \omega^+ ) \f$ (the cells being
 * half-open). Its value \f$ H_t( k , n^M , c ) \f$ is therefore not larger
 * than the cost of the instants after \f$ t \f$ of any schedule on at \f$ t
 * \f$ in \f$ C_c \f$ with a label of core \f$ k \f$ and counter \f$ n^M \f$,
 * and a state \f$ ( \tau , \ell , F ) \f$ is removed if \f$ \min_{ p \in C_c }
 * F( p ) + H_t( k , n^M , c ) > U \f$ for every cell \f$ C_c \f$ (taken
 * closed) that meets its domain. The grid has \f$ G = \min\{ 128 , \max\{ 16 ,
 * 2^{18} / ( T K M ) \} \} \f$ cells, \f$ K \f$ and \f$ M \f$ being the
 * numbers of cores and of values of the counter, so that building the bound
 * takes \f$ O( 2^{18} ) \f$ operations unless the grid is at its coarsest; it
 * replaces the bound of ThermalUnitExtDPSolver that depends on the run-length,
 * and it is built once more than 256 on-states are kept at an instant [see
 * completion_bound_after()].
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
 * labeled by the mode, the lockout, the band and the counters of the day of
 * the unit [see NuclearUnitRules], with the bound of the completion of the
 * file comment. */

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
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*----------------------- PROTECTED METHODS --------------------------------*/
/*--------------------------------------------------------------------------*/
 // the bound of the completion [see the file comment]

 void prepare_completion_bound( const std::vector< PQFun > & disc ,
                                const std::vector< double > & qd ) override;

 bool completion_bound( Index t , Index tau , Index lab , const PQFun & F ,
                        const OnSlot & m , double lev ) const override;

 std::size_t completion_bound_after( void ) const override {
  return( 256 );
  }

 /// the least cost of being on at s with the output in [ a , b ]
 double least_on_cost( Index s , const PQFun & disc , double qd , double a ,
                       double b ) const;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 /// the cost-to-go of the relaxation of the rules on a grid of the output
 /// [see prepare_completion_bound()]: f_cb_H[ ( t * f_cb_nc + k * f_nc + m )
 /// * f_cb_g + c ] is the bound at t for the core k, m modulations in the
 /// day and the cell c, empty if it has not been computed
 std::vector< double > f_cb_H;
 double f_cb_p0{};    ///< the left end of the grid
 double f_cb_h{};     ///< the width of a cell
 Index f_cb_g{};      ///< the number of cells
 Index f_cb_nc{};     ///< the number of cores times f_nc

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
