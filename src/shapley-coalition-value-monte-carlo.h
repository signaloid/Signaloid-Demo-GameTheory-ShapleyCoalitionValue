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

#pragma once

#include <stdint.h>
#include "kernel.h"

/**
 *	@brief	Evaluate one Monte Carlo sample of the value function v(S) of a
 *		coalition. Each criterion value is one draw from its Beta
 *		posterior, and the utility is their signed, weighted sum.
 *
 *	@param	config		: Benchmark configuration.
 *	@param	coalition	: Bitmask: bit j set -> source j in coalition.
 *	@return			: One sample of the coalition utility.
 */
double
calculateCoalitionValueMonteCarlo(const BenchmarkConfig * config, uint32_t coalition);

/**
 *	@brief	One Monte Carlo sample of the Shapley value of source 0, by exact
 *		enumeration of the subsets that exclude it. Every coalition value
 *		is an independent draw.
 *
 *	@param	config		: Benchmark configuration.
 *	@return			: One sample of the Shapley value of source 0.
 */
double
calculateShapleyValueMonteCarlo(const BenchmarkConfig * config);
