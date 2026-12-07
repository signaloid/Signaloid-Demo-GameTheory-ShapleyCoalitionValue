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
#include "shapley-coalition-value-uxhw.h"
#include "uncertain-modifier.h"

__attribute__((noinline)) uncertain double
calculateCoalitionValueUxHw(const BenchmarkConfig * config, uint32_t coalition)
{
	uncertain double utility = 0.0;

	for (size_t ii = 0; ii < config->numCriteria; ii++)
	{
		double  alpha;
		double  beta;

		calculateCoalitionBetaPosterior(config, coalition, ii, &alpha, &beta);

		/*
		 *	The exact Beta posterior from the UxHw API. Each call returns a
		 *	new, independent distribution.
		 */
		const uncertain double value = UxHwDoubleBetaDist(alpha, beta);

		/*
		 *	The minimise sign is folded into the scalar weight, which avoids
		 *	a phi node on a distributional value.
		 */
		utility = UxHwDoubleGetIndependentCopy(utility + config->signedWeights[ii] * value);
	}

	return utility;
}

/*
 *	A separate, non-inlined function keeps the loop-carried distribution out
 *	of the output dispatch, which the UxHw pass cannot compile with the
 *	uncertain type modifier on.
 */
__attribute__((noinline)) uncertain double
calculateShapleyValueUxHw(const BenchmarkConfig * config)
{
	uncertain double    shapleyAccum    = 0.0;
	const uint32_t      subsetCount     = 1u << (config->numSources - 1);

	/*
	 *	Enumerate the subsets that exclude source 0: bit 0 is clear, so
	 *	the subset is the counter shifted left by one.
	 */
	for (uint32_t counter = 0; counter < subsetCount; counter++)
	{
		const uint32_t          subset      = counter << 1;
		const uncertain double  qWith       = calculateCoalitionValueUxHw(config, subset | 1u);
		const uncertain double  qWithout    = calculateCoalitionValueUxHw(config, subset);

		shapleyAccum += config->shapleyWeights[coalitionSize(subset)] * (qWith - qWithout);
	}

	return shapleyAccum;
}
