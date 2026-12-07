/*
 *	Copyright (c) 2026, Signaloid.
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

#include <stddef.h>
#include <stdint.h>
#include <uxhw.h>
#include "kernel.h"
#include "shapley-coalition-value-monte-carlo.h"

double
calculateCoalitionValueMonteCarlo(const BenchmarkConfig * config, uint32_t coalition)
{
	double utility = 0.0;

	for (size_t ii = 0; ii < config->numCriteria; ii++)
	{
		double  alpha;
		double  beta;

		calculateCoalitionBetaPosterior(config, coalition, ii, &alpha, &beta);

		/*
		 *	One draw from the Beta posterior. Natively, the compatibility
		 *	layer samples it with the GSL generator. The cast keeps the
		 *	Monte Carlo path scalar when the uncertain type modifier is on.
		 */
		const double value = (double) UxHwDoubleBetaDist(alpha, beta);

		utility += config->signedWeights[ii] * value;
	}

	return utility;
}

double
calculateShapleyValueMonteCarlo(const BenchmarkConfig * config)
{
	double          shapleyAccum    = 0.0;
	const uint32_t  subsetCount     = 1u << (config->numSources - 1);

	/*
	 *	Enumerate the subsets that exclude source 0: bit 0 is clear, so
	 *	the subset is the counter shifted left by one.
	 */
	for (uint32_t counter = 0; counter < subsetCount; counter++)
	{
		const uint32_t  subset      = counter << 1;
		const double    qWith       = calculateCoalitionValueMonteCarlo(config, subset | 1u);
		const double    qWithout    = calculateCoalitionValueMonteCarlo(config, subset);

		shapleyAccum += config->shapleyWeights[coalitionSize(subset)] * (qWith - qWithout);
	}

	return shapleyAccum;
}
