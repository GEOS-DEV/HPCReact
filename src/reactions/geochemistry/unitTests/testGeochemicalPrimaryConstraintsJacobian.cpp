/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: (BSD-3-Clause)
 *
 * Copyright (c) 2025- Lawrence Livermore National Security LLC
 * All rights reserved
 *
 * See top level LICENSE files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * Checks the jacobian of every primary species constraint row of the initial equilibrium solve
 * (aggregateConcentration, pX, chargeBalance, mineralEquilibrium) against a forward difference of
 * its residual, at a fixed composition.
 */

#include "reactions/unitTestUtilities/equilibriumReactionsTestUtilities.hpp"
#include "../GeochemicalSystems.hpp"

#include <cmath>

using namespace hpcReact;
using namespace hpcReact::geochemistry;
using namespace hpcReact::reactionsSystems;

namespace
{

/**
 * @brief Compare the jacobian of computeResidualAndJacobianPrimaryConcentrations with a forward
 *        difference of its residual.
 * @param relativeTolerance tolerance relative to max(1, |dR/dlnC|).
 */
template< typename ACTIVITY_MODEL, typename PARAMS_DATA >
void checkJacobian( PARAMS_DATA const & params,
                    typename ACTIVITY_MODEL::Params const & activityParams,
                    PrimarySpeciesConstraintType const (&constraintType)[PARAMS_DATA::numPrimarySpecies()],
                    int const (&constraintReactionIndex)[PARAMS_DATA::numPrimarySpecies()],
                    double const (&constraintValue)[PARAMS_DATA::numPrimarySpecies()],
                    double const (&logPrimarySpeciesConcentration)[PARAMS_DATA::numPrimarySpecies()],
                    double const relativeTolerance )
{
  using EquilibriumReactionsType = EquilibriumReactions< double, int, int, ACTIVITY_MODEL >;
  static constexpr int numPrimarySpecies = PARAMS_DATA::numPrimarySpecies();
  static constexpr int numSecondarySpecies = PARAMS_DATA::numSecondarySpecies();

  double logSecondarySpeciesConcentration[numSecondarySpecies] = { 0.0 };
  double aggregatePrimarySpeciesConcentration[numPrimarySpecies] = { 0.0 };

  double residual[numPrimarySpecies] = { 0.0 };
  CArrayWrapper< double, numPrimarySpecies, numPrimarySpecies > jacobian;
  EXPECT_TRUE( EquilibriumReactionsType::computeResidualAndJacobianPrimaryConcentrations( 298.15,
                                                                                          params,
                                                                                          activityParams,
                                                                                          constraintType,
                                                                                          constraintReactionIndex,
                                                                                          constraintValue,
                                                                                          logPrimarySpeciesConcentration,
                                                                                          residual,
                                                                                          jacobian,
                                                                                          logSecondarySpeciesConcentration,
                                                                                          aggregatePrimarySpeciesConcentration ) );

  double constexpr perturbation = 1.0e-7;

  for( int j = 0; j < numPrimarySpecies; ++j )
  {
    double logPrimaryPerturbed[numPrimarySpecies];
    for( int k = 0; k < numPrimarySpecies; ++k )
    {
      logPrimaryPerturbed[k] = logPrimarySpeciesConcentration[k];
    }
    logPrimaryPerturbed[j] += perturbation;

    double residualPerturbed[numPrimarySpecies] = { 0.0 };
    CArrayWrapper< double, numPrimarySpecies, numPrimarySpecies > jacobianPerturbed;
    EquilibriumReactionsType::computeResidualAndJacobianPrimaryConcentrations( 298.15,
                                                                               params,
                                                                               activityParams,
                                                                               constraintType,
                                                                               constraintReactionIndex,
                                                                               constraintValue,
                                                                               logPrimaryPerturbed,
                                                                               residualPerturbed,
                                                                               jacobianPerturbed,
                                                                               logSecondarySpeciesConcentration,
                                                                               aggregatePrimarySpeciesConcentration );

    for( int i = 0; i < numPrimarySpecies; ++i )
    {
      double const dResidual_dLogC = ( residualPerturbed[i] - residual[i] ) / perturbation;
      // The solve stores jacobian = -dResidual/dlnC.
      EXPECT_NEAR( jacobian( i, j ), -dResidual_dLogC, relativeTolerance * fmax( 1.0, fabs( dResidual_dLogC ) ) )
        << "row " << i << ", column " << j;
    }
  }
}

} // namespace

//******************************************************************************
// Carbonate brine with every row type at once: pX on H+, calcite (kinetic reaction 0) on Ca+2,
// charge balance on Cl-, aggregate concentration on the rest.
TEST( testGeochemicalPrimaryConstraintsJacobian, carbonate_Bdot )
{
  static constexpr int numPrimarySpecies = carbonateSystemType::numPrimarySpecies();

  // H+, HCO3-, Ca+2, SO4-2, Cl-, Mg+2, Na+
  PrimarySpeciesConstraintType const constraintType[numPrimarySpecies] =
  {
    PrimarySpeciesConstraintType::pX,
    PrimarySpeciesConstraintType::AggregateConcentration,
    PrimarySpeciesConstraintType::MineralEquilibrium,
    PrimarySpeciesConstraintType::AggregateConcentration,
    PrimarySpeciesConstraintType::ChargeBalance,
    PrimarySpeciesConstraintType::AggregateConcentration,
    PrimarySpeciesConstraintType::AggregateConcentration
  };
  int const constraintReactionIndex[numPrimarySpecies] = { -1, -1, 0, -1, -1, -1, -1 };
  double const constraintValue[numPrimarySpecies] = { 7.5, 2.0e-3, 0.0, 3.21e-2, 0.0, 1.65e-2, 1.09 };
  double const logPrimarySpeciesConcentration[numPrimarySpecies] =
  { log( 3.0e-8 ), log( 2.0e-3 ), log( 5.0e-3 ), log( 3.21e-2 ), log( 1.2 ), log( 1.65e-2 ), log( 1.09 ) };

  checkJacobian< carbonateNosolidActivityType >( carbonateSystem,
                                                 carbonateNosolidActivityParamsEQ36,
                                                 constraintType,
                                                 constraintReactionIndex,
                                                 constraintValue,
                                                 logPrimarySpeciesConcentration,
                                                 1.0e-5 );
}

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );
  int const result = RUN_ALL_TESTS();
  return result;
}
