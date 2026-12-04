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


#pragma once

#include "common/constants.hpp"
#include "common/CArrayWrapper.hpp"
#include "common/macros.hpp"

#include <math.h>
#include <stdexcept>
#include <string>
#include <utility>

namespace hpcReact
{
namespace reactionsSystems
{

/**
 * @brief Selects which rate law is used to evaluate kinetic reaction rates.
 */
enum class ReactionRateLawOption : int
{
  /// \f$ \dot{R}_r = k^f_r \prod [C_i]^{-\nu_{ri}} - k^r_r \prod [C_i]^{\nu_{ri}} \f$
  Elementary = 0,
  /// \f$ \dot{R}_r = k_r A_r ( 1 - Q_r / K_r ) \f$
  Affinity = 1
};

/**
 * @brief Selects the constraint that closes one row of the aggregate equilibrium solve.
 */
enum class PrimarySpeciesConstraintType : int
{
  /// Enforce the target aggregate (total) concentration of primary species i.
  AggregateConcentration = 0,

  /// Enforce the target pX of species (-log_{10} a_i). This is pH when species i is H+.
  pX = 1,

  /// Enforce electroneutrality. Replace concentration constraint for at most one primary species.
  ChargeBalance = 2,

  /// Enforce a kinetic (mineral) reaction at a target saturation index log10(Q/K), 0 = saturated.
  MineralEquilibrium = 3
};

template< typename REAL_TYPE,
          typename INT_TYPE,
          typename INDEX_TYPE,
          int NUM_SPECIES,
          int NUM_REACTIONS,
          int NUM_SURFACE_REACTIONS = 0 >
struct EquilibriumReactionsParameters
{
  using RealType = REAL_TYPE;
  using IntType = INT_TYPE;
  using IndexType = INDEX_TYPE;

  HPCREACT_HOST_DEVICE static constexpr IndexType numSpecies() { return NUM_SPECIES; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numReactions() { return NUM_REACTIONS; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numSurfaceReactions() { return NUM_SURFACE_REACTIONS; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numAqueousReactions() { return numReactions() - numSurfaceReactions(); }

  HPCREACT_HOST_DEVICE static constexpr IndexType numPrimarySpecies() { return numSpecies() - numReactions(); }

  HPCREACT_HOST_DEVICE static constexpr IndexType numSecondarySpecies() { return numSpecies() - numPrimarySpecies(); }

  HPCREACT_HOST_DEVICE
  constexpr
  EquilibriumReactionsParameters( CArrayWrapper< IndexType, NUM_REACTIONS, NUM_SPECIES > const & stoichiometricMatrix,
                                  CArrayWrapper< RealType, NUM_REACTIONS > const & equilibriumConstant,
                                  CArrayWrapper< IntType, NUM_REACTIONS > const & mobileSecondarySpeciesFlag,
                                  CArrayWrapper< IndexType, NUM_REACTIONS > const & waterStoichiometry = {} ):
    m_stoichiometricMatrix( stoichiometricMatrix ),
    m_waterStoichiometry( waterStoichiometry ),
    m_equilibriumConstant( equilibriumConstant ),
    m_mobileSecondarySpeciesFlag( mobileSecondarySpeciesFlag )
  {}


  HPCREACT_HOST_DEVICE IndexType stoichiometricMatrix( IndexType const r, int const i ) const { return m_stoichiometricMatrix[r][i]; }
  HPCREACT_HOST_DEVICE IndexType waterStoichiometry( IndexType const r ) const { return m_waterStoichiometry[r]; }
  HPCREACT_HOST_DEVICE RealType equilibriumConstant( IndexType const r ) const { return m_equilibriumConstant[r]; }
  HPCREACT_HOST_DEVICE IntType mobileSecondarySpeciesFlag( IndexType const r ) const { return m_mobileSecondarySpeciesFlag[r]; }

  CArrayWrapper< IndexType, NUM_REACTIONS, NUM_SPECIES > m_stoichiometricMatrix;

  /// Stoichiometric coefficient of H2O. Defaults to all-zero.
  CArrayWrapper< IndexType, NUM_REACTIONS > m_waterStoichiometry;

  CArrayWrapper< RealType, NUM_REACTIONS > m_equilibriumConstant;
  CArrayWrapper< IntType, NUM_REACTIONS > m_mobileSecondarySpeciesFlag;
};

template< typename REAL_TYPE,
          typename INT_TYPE,
          typename INDEX_TYPE,
          int NUM_SPECIES,
          int NUM_REACTIONS >
struct KineticReactionsParameters
{
  using RealType = REAL_TYPE;
  using IntType = INT_TYPE;
  using IndexType = INDEX_TYPE;

  HPCREACT_HOST_DEVICE static constexpr IndexType numSpecies() { return NUM_SPECIES; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numReactions() { return NUM_REACTIONS; }

  HPCREACT_HOST_DEVICE
  constexpr KineticReactionsParameters( CArrayWrapper< IndexType, NUM_REACTIONS, NUM_SPECIES > const & stoichiometricMatrix,
                                        CArrayWrapper< RealType, NUM_REACTIONS > const & rateConstantForward,
                                        CArrayWrapper< RealType, NUM_REACTIONS > const & rateConstantReverse,
                                        CArrayWrapper< RealType, NUM_REACTIONS > const & equilibriumConstant,
                                        ReactionRateLawOption const reactionRateLawOption,
                                        CArrayWrapper< IndexType, NUM_REACTIONS > const & waterStoichiometry = {} ):
    m_stoichiometricMatrix( stoichiometricMatrix ),
    m_waterStoichiometry( waterStoichiometry ),
    m_rateConstantForward( rateConstantForward ),
    m_rateConstantReverse( rateConstantReverse ),
    m_equilibiriumConstant( equilibriumConstant ), // Initialize to empty array
    m_reactionRateLawOption( reactionRateLawOption )
  {}


  HPCREACT_HOST_DEVICE IndexType stoichiometricMatrix( IndexType const r, int const i ) const { return m_stoichiometricMatrix[r][i]; }
  HPCREACT_HOST_DEVICE IndexType waterStoichiometry( IndexType const r ) const { return m_waterStoichiometry[r]; }
  HPCREACT_HOST_DEVICE RealType rateConstantForward( IndexType const r ) const { return m_rateConstantForward[r]; }
  HPCREACT_HOST_DEVICE RealType rateConstantReverse( IndexType const r ) const { return m_rateConstantReverse[r]; }
  HPCREACT_HOST_DEVICE RealType equilibriumConstant( IndexType const r ) const { return m_rateConstantForward[r] / m_rateConstantReverse[r]; }

  HPCREACT_HOST_DEVICE ReactionRateLawOption reactionRateLawOption() const { return m_reactionRateLawOption; }

  CArrayWrapper< IndexType, NUM_REACTIONS, NUM_SPECIES > m_stoichiometricMatrix;

  /// Stoichiometric coefficient of H2O. Defaults to all-zero.
  CArrayWrapper< IndexType, NUM_REACTIONS > m_waterStoichiometry;

  CArrayWrapper< RealType, NUM_REACTIONS > m_rateConstantForward;
  CArrayWrapper< RealType, NUM_REACTIONS > m_rateConstantReverse;
  CArrayWrapper< RealType, NUM_REACTIONS > m_equilibiriumConstant;

  ReactionRateLawOption m_reactionRateLawOption;
};



template< typename REAL_TYPE,
          typename INT_TYPE,
          typename INDEX_TYPE,
          int NUM_SPECIES,
          int NUM_REACTIONS,
          int NUM_EQ_REACTIONS >
struct MixedReactionsParameters
{

  using RealType = REAL_TYPE;
  using IntType = INT_TYPE;
  using IndexType = INDEX_TYPE;

  constexpr MixedReactionsParameters() = default;

  constexpr MixedReactionsParameters( CArrayWrapper< IndexType, NUM_REACTIONS, NUM_SPECIES > const & stoichiometricMatrix,
                                      CArrayWrapper< RealType, NUM_REACTIONS > const & equilibriumConstant,
                                      CArrayWrapper< RealType, NUM_REACTIONS > const & rateConstantForward,
                                      CArrayWrapper< RealType, NUM_REACTIONS > const & rateConstantReverse,
                                      CArrayWrapper< IntType, NUM_REACTIONS > const & mobileSecondarySpeciesFlag,
                                      ReactionRateLawOption const reactionRateLawOption = ReactionRateLawOption::Affinity,
                                      CArrayWrapper< IndexType, NUM_REACTIONS > const & waterStoichiometry = {} ):
    m_stoichiometricMatrix( stoichiometricMatrix ),
    m_waterStoichiometry( waterStoichiometry ),
    m_equilibriumConstant( equilibriumConstant ),
    m_rateConstantForward( rateConstantForward ),
    m_rateConstantReverse( rateConstantReverse ),
    m_mobileSecondarySpeciesFlag( mobileSecondarySpeciesFlag ),
    m_reactionRateLawOption( reactionRateLawOption )
  {}

  HPCREACT_HOST_DEVICE static constexpr IndexType numReactions() { return NUM_REACTIONS; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numKineticReactions() { return NUM_REACTIONS - NUM_EQ_REACTIONS; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numEquilibriumReactions() { return NUM_EQ_REACTIONS; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numSpecies() { return NUM_SPECIES; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numPrimarySpecies() { return NUM_SPECIES - NUM_EQ_REACTIONS; }

  HPCREACT_HOST_DEVICE static constexpr IndexType numSecondarySpecies() { return NUM_EQ_REACTIONS; }

  HPCREACT_HOST_DEVICE
  constexpr
  EquilibriumReactionsParameters< RealType, IntType, IndexType, numSpecies(), numEquilibriumReactions() >
  equilibriumReactionsParameters() const
  {
    CArrayWrapper< IndexType, numEquilibriumReactions(), numSpecies() > eqMatrix{};
    CArrayWrapper< RealType, numEquilibriumReactions() > eqConstants{};
    CArrayWrapper< IntType, numEquilibriumReactions() > mobileSpeciesFlags{};
    CArrayWrapper< IndexType, numEquilibriumReactions() > eqWaterStoichiometry{};

    for( IntType i = 0; i < numEquilibriumReactions(); ++i )
    {
      for( IntType j = 0; j < numSpecies(); ++j )
      {
        eqMatrix( i, j ) = m_stoichiometricMatrix( i, j );
      }
      eqConstants( i ) = m_equilibriumConstant( i );
      mobileSpeciesFlags( i ) = m_mobileSecondarySpeciesFlag( i );
      eqWaterStoichiometry( i ) = m_waterStoichiometry( i );
    }

    return { eqMatrix, eqConstants, mobileSpeciesFlags, eqWaterStoichiometry };
  }

  HPCREACT_HOST_DEVICE
  constexpr
  KineticReactionsParameters< RealType, IntType, IndexType, numSpecies(), numKineticReactions() >
  kineticReactionsParameters() const
  {
    CArrayWrapper< IndexType, numKineticReactions(), numSpecies() > kineticMatrix{};
    CArrayWrapper< RealType, numKineticReactions() > rateConstantForward{};
    CArrayWrapper< RealType, numKineticReactions() > rateConstantReverse{};
    CArrayWrapper< RealType, numKineticReactions() > equilibriumConstant{};
    CArrayWrapper< IndexType, numKineticReactions() > kineticWaterStoichiometry{};

    for( IndexType i = 0; i < numKineticReactions(); ++i )
    {
      for( IndexType j = 0; j < numSpecies(); ++j )
      {
        kineticMatrix( i, j ) = m_stoichiometricMatrix( numEquilibriumReactions() + i, j );
      }
      rateConstantForward( i ) = m_rateConstantForward( numEquilibriumReactions() + i );
      rateConstantReverse( i ) = m_rateConstantReverse( numEquilibriumReactions() + i );
      equilibriumConstant( i ) = m_equilibriumConstant( numEquilibriumReactions() + i );
      kineticWaterStoichiometry( i ) = m_waterStoichiometry( numEquilibriumReactions() + i );
    }

    return { kineticMatrix, rateConstantForward, rateConstantReverse, equilibriumConstant, m_reactionRateLawOption,
             kineticWaterStoichiometry };
  }

  HPCREACT_HOST_DEVICE
  void verifyParameterConsistency()
  {
    static constexpr int num_digits = 12;
    for( int i = 0; i < numReactions(); ++i )
    {
      RealType & K = m_equilibriumConstant[i];
      RealType & kf = m_rateConstantForward[i];
      RealType & kr = m_rateConstantReverse[i];

      // Count the number of valid inputs
      int const numSpecified = (K > 0.0) + (kf > 0.0) + (kr > 0.0);

      if( numSpecified < 2 )
      {
        throw std::runtime_error( "Error: At least two values must be specified for reaction " + std::to_string( i ));
      }
      else if( numSpecified == 2 )
      {
        if( K < 0.0 )       { K = kf / kr; }
        else if( kf < 0.0 ) { kf = K * kr; }
        else if( kr < 0.0 ) { kr = kf / K; }
      }
      else // numSpecified == 3
      {
        RealType const absDiff = fabs( K - ( kf / kr ) );
        RealType const effectiveMagnitude = fmax( fabs( K ), fabs( kf/kr ));
        RealType const tolerance = effectiveMagnitude * pow( 10, -num_digits );
        if( absDiff > tolerance ) // Tolerance for floating point precision
        {
          throw std::runtime_error( "Error: Inconsistent equilibrium relation for reaction " + std::to_string( i ));
        }
      }
    }
  }

  HPCREACT_HOST_DEVICE IndexType stoichiometricMatrix( IndexType const r, int const i ) const { return m_stoichiometricMatrix[r][i]; }
  HPCREACT_HOST_DEVICE IndexType waterStoichiometry( IndexType const r ) const { return m_waterStoichiometry[r]; }
  HPCREACT_HOST_DEVICE RealType equilibriumConstant( IndexType const r ) const { return m_equilibriumConstant[r]; }
  HPCREACT_HOST_DEVICE RealType rateConstantForward( IndexType const r ) const { return m_rateConstantForward[r]; }
  HPCREACT_HOST_DEVICE RealType rateConstantReverse( IndexType const r ) const { return m_rateConstantReverse[r]; }
  HPCREACT_HOST_DEVICE IntType mobileSecondarySpeciesFlag( IndexType const r ) const { return m_mobileSecondarySpeciesFlag[r]; }

  CArrayWrapper< IndexType, NUM_REACTIONS, NUM_SPECIES > m_stoichiometricMatrix;

  /// Stoichiometric coefficient of H2O. Defaults to all-zero.
  CArrayWrapper< IndexType, NUM_REACTIONS > m_waterStoichiometry;

  CArrayWrapper< RealType, NUM_REACTIONS > m_equilibriumConstant;
  CArrayWrapper< RealType, NUM_REACTIONS > m_rateConstantForward;
  CArrayWrapper< RealType, NUM_REACTIONS > m_rateConstantReverse;
  CArrayWrapper< IntType, NUM_REACTIONS > m_mobileSecondarySpeciesFlag;

  ReactionRateLawOption m_reactionRateLawOption = ReactionRateLawOption::Affinity;
};



} // namespace solidStateBattery
} // namespace hpcReact
