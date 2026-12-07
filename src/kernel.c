/*
 *	Copyright (c) 2023-2026, Signaloid.
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a copy
 *	of this software and associated documentation files (the "Software"), to deal
 *	in the Software without restriction, including without limitation the rights
 *	to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 *	copies of the Software, and to permit persons to whom the Software is
 *	furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in all
 *	copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 *	AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 *	OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 *	SOFTWARE.
 */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "kernel.h"
#include "shapley-coalition-value-uxhw.h"
#include "shapley-coalition-value-monte-carlo.h"
#include "uncertain-modifier.h"

/**
 *	@brief	Draw a uniform sample in [0, 1) from the xorshift64 generator.
 *		The state must be nonzero: xorshift64 maps zero to zero.
 *
 *	@param	state	: PRNG state, advanced in place.
 *	@return		: Uniform sample in [0, 1).
 */
static double
uniformRandomXorshift64(uint64_t * state)
{
	uint64_t xx = *state;

	xx      ^= xx << 13;
	xx      ^= xx >> 7;
	xx      ^= xx << 17;
	*state  = xx;

	return (double) (xx >> 11) / 9007199254740992.0;
}

uint8_t
coalitionSize(uint32_t coalition)
{
	uint8_t count = 0;

	while (coalition)
	{
		count       += (coalition & 1);
		coalition   >>= 1;
	}

	return count;
}

void
calculateCoalitionBetaPosterior(
	const BenchmarkConfig * config,
	uint32_t                coalition,
	size_t                  criterion,
	double *                alpha,
	double *                beta)
{
	double  coalAlpha   = 1.0;
	double  coalBeta    = 1.0;

	for (size_t jj = 0; jj < config->numSources; jj++)
	{
		if (coalition & (1u << jj))
		{
			coalAlpha   += config->alphas[jj][criterion] - 1.0;
			coalBeta    += config->betas[jj][criterion] - 1.0;
		}
	}

	/*  Clamp to valid Beta parameters  */
	if (coalAlpha < 0.01)
	{
		coalAlpha = 0.01;
	}

	if (coalBeta < 0.01)
	{
		coalBeta = 0.01;
	}

	*alpha  = coalAlpha;
	*beta   = coalBeta;

	return;
}

/**
 *	@brief	Generate synthetic benchmark configuration.
 *
 *		Creates a reproducible benchmark configuration with varied
 *		source strengths and criterion weights.
 *
 *		Also precomputes the scalar weights that both kernels use: the
 *		normalised, signed criterion weights and the Shapley weight of
 *		each subset size.
 *
 *	@param	parameters	: Benchmark parameters (M, N and the seed).
 *	@param	config		: Output: benchmark configuration.
 */
static void
generateBenchmarkConfig(const KernelParameters * parameters, BenchmarkConfig * config)
{
	const size_t    numSources  = parameters->numSources;
	const size_t    numCriteria = parameters->numCriteria;
	uint64_t        rng         = parameters->seed;

	config->numSources  = numSources;
	config->numCriteria = numCriteria;

	/*  Generate criterion weights and directions  */
	for (size_t ii = 0; ii < numCriteria; ii++)
	{
		config->weights[ii]     = 0.5 + 2.5 * uniformRandomXorshift64(&rng);
		config->directions[ii]  = (uniformRandomXorshift64(&rng) < 0.3) ? 1 : 0;
	}

	/*  Generate per-source per-criterion Beta parameters  */
	for (size_t jj = 0; jj < numSources; jj++)
	{
		/*
		 *	Assign source strength tier:
		 *	  ~40% informative (high evidence)
		 *	  ~40% moderate
		 *	  ~20% weak
		 */
		const double    tier = uniformRandomXorshift64(&rng);
		double          strengthScale;

		if (tier < 0.4)
		{
			strengthScale = 20.0 + 30.0 * uniformRandomXorshift64(&rng);
		}
		else if (tier < 0.8)
		{
			strengthScale = 5.0 + 15.0 * uniformRandomXorshift64(&rng);
		}
		else
		{
			strengthScale = 1.5 + 3.5 * uniformRandomXorshift64(&rng);
		}

		for (size_t ii = 0; ii < numCriteria; ii++)
		{
			/*
			 *	Generate a random "knowledge level" p in (0.1, 0.9)
			 *	and set alpha = p * strength, beta = (1-p) * strength.
			 */
			const double pp = 0.1 + 0.8 * uniformRandomXorshift64(&rng);

			config->alphas[jj][ii]  = pp * strengthScale + 1.0;
			config->betas[jj][ii]   = (1.0 - pp) * strengthScale + 1.0;
		}

		/*
		 *	Make some sources redundant with the previous source:
		 *	~15% chance of copying parameters from the previous source
		 *	with small perturbation.
		 */
		if (jj > 0 && uniformRandomXorshift64(&rng) < 0.15)
		{
			for (size_t ii = 0; ii < numCriteria; ii++)
			{
				config->alphas[jj][ii] = config->alphas[jj - 1][ii]
				                         * (0.9 + 0.2 * uniformRandomXorshift64(&rng));
				config->betas[jj][ii] = config->betas[jj - 1][ii]
				                        * (0.9 + 0.2 * uniformRandomXorshift64(&rng));
			}
		}
	}

	/*
	 *	Normalise the criterion weights and fold in the sign of minimise
	 *	criteria.
	 */
	double weightSum = 0.0;

	for (size_t ii = 0; ii < numCriteria; ii++)
	{
		weightSum += config->weights[ii];
	}

	if (weightSum < 1e-12)
	{
		weightSum = 1.0;
	}

	for (size_t ii = 0; ii < numCriteria; ii++)
	{
		const double weight = config->weights[ii] / weightSum;

		config->signedWeights[ii] = (config->directions[ii] == 1) ? -weight : weight;
	}

	/*
	 *	Shapley weight |S|! (M - |S| - 1)! / M! for each subset size |S|.
	 */
	double factorials[kMaxSources + 1];

	factorials[0] = 1.0;

	for (size_t ii = 1; ii <= numSources; ii++)
	{
		factorials[ii] = factorials[ii - 1] * (double) ii;
	}

	for (size_t ii = 0; ii < numSources; ii++)
	{
		config->shapleyWeights[ii] = (factorials[ii] * factorials[numSources - ii - 1]) / factorials[numSources];
	}

	return;
}

/*
 *	Coalition bitmasks of the outputs. Grand coalition: all sources present.
 *	Medium coalition: the first floor(M/2) sources. Empty coalition: no
 *	sources, so every criterion reverts to the prior Beta(1, 1).
 */
static uint32_t
grandCoalition(const BenchmarkConfig * config)
{
	return (1u << config->numSources) - 1;
}

static uint32_t
mediumCoalition(const BenchmarkConfig * config)
{
	return (1u << (config->numSources / 2)) - 1;
}

void
calculateOutputUxHw(const KernelParameters * parameters, size_t outputSelect, uncertain double *  outputVariables)
{
	const bool      calculateAllOutputs = (outputSelect == kOutputDistributionIndexMax);
	BenchmarkConfig config;

	generateBenchmarkConfig(parameters, &config);

	if (calculateAllOutputs || (outputSelect == kOutputDistributionIndexGrandCoalition))
	{
		outputVariables[kOutputDistributionIndexGrandCoalition] = calculateCoalitionValueUxHw(&config, grandCoalition(&config));
	}

	if (calculateAllOutputs || (outputSelect == kOutputDistributionIndexMediumCoalition))
	{
		outputVariables[kOutputDistributionIndexMediumCoalition] = calculateCoalitionValueUxHw(&config, mediumCoalition(&config));
	}

	if (calculateAllOutputs || (outputSelect == kOutputDistributionIndexEmptyCoalition))
	{
		outputVariables[kOutputDistributionIndexEmptyCoalition] = calculateCoalitionValueUxHw(&config, 0);
	}

	if (calculateAllOutputs || (outputSelect == kOutputDistributionIndexMarginalContrib))
	{
		/*
		 *	Marginal contribution of source 0 to the grand coalition,
		 *	v(N) - v(N \ {0}), as a difference of two distributions.
		 */
		const uncertain double  vGrand      = calculateCoalitionValueUxHw(&config, grandCoalition(&config));
		const uncertain double  vWithout0   = calculateCoalitionValueUxHw(&config, grandCoalition(&config) & ~1u);

		outputVariables[kOutputDistributionIndexMarginalContrib] = vGrand - vWithout0;
	}

	if (calculateAllOutputs || (outputSelect == kOutputDistributionIndexShapleySource0))
	{
		outputVariables[kOutputDistributionIndexShapleySource0] = calculateShapleyValueUxHw(&config);
	}

	return;
}

/**
 *	@brief	One Monte Carlo sample of a single output.
 *
 *	@param	config		: Benchmark configuration.
 *	@param	outputSelect	: Output to compute. Must be a single output.
 *	@return			: One sample of the selected output.
 */
static double
sampleOutputMonteCarlo(const BenchmarkConfig * config, size_t outputSelect)
{
	switch (outputSelect)
	{
		case kOutputDistributionIndexGrandCoalition:
			return calculateCoalitionValueMonteCarlo(config, grandCoalition(config));

		case kOutputDistributionIndexMediumCoalition:
			return calculateCoalitionValueMonteCarlo(config, mediumCoalition(config));

		case kOutputDistributionIndexEmptyCoalition:
			return calculateCoalitionValueMonteCarlo(config, 0);

		case kOutputDistributionIndexMarginalContrib:
		{
			const double    vGrand      = calculateCoalitionValueMonteCarlo(config, grandCoalition(config));
			const double    vWithout0   = calculateCoalitionValueMonteCarlo(config, grandCoalition(config) & ~1u);

			return vGrand - vWithout0;
		}

		case kOutputDistributionIndexShapleySource0:
			return calculateShapleyValueMonteCarlo(config);

		default:
			return 0.0;
	}
}

void
calculateOutputMonteCarlo(
	const KernelParameters *    parameters,
	size_t                      outputSelect,
	size_t                      numberOfMonteCarloIterations,
	uncertain double *          outputVariables,
	double *                    monteCarloOutputSamples)
{
	BenchmarkConfig config;

	/*
	 *	The configuration depends only on the seed, so it is generated once
	 *	rather than once per iteration.
	 */
	generateBenchmarkConfig(parameters, &config);

	for (size_t ii = 0; ii < numberOfMonteCarloIterations; ii++)
	{
		monteCarloOutputSamples[ii] = sampleOutputMonteCarlo(&config, outputSelect);
	}

	outputVariables[outputSelect] = monteCarloOutputSamples[numberOfMonteCarloIterations - 1];

	return;
}
