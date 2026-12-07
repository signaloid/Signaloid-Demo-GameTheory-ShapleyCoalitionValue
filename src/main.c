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

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdbool.h>
#include <time.h>
#include <uxhw.h>
#include "utilities.h"
#include "kernel.h"
#include "common.h"
#include "uncertain-modifier.h"

int
main(int argc, char *  argv[])
{
	CommandLineArguments        arguments = { 0 };
	uncertain double            outputVariables[kOutputDistributionIndexMax] = { 0 };
	double                      outputVariablesScalar[kOutputDistributionIndexMax];
	const char *                outputVariableNames[kOutputDistributionIndexMax] = {
		[kOutputDistributionIndexGrandCoalition]    = "grandCoalitionUtility",
		[kOutputDistributionIndexMediumCoalition]   = "mediumCoalitionUtility",
		[kOutputDistributionIndexEmptyCoalition]    = "emptyCoalitionUtility",
		[kOutputDistributionIndexMarginalContrib]   = "marginalContribution",
		[kOutputDistributionIndexShapleySource0]    = "shapleySource0"
	};
	const char *                outputVariableDescriptions[kOutputDistributionIndexMax] = {
		[kOutputDistributionIndexGrandCoalition]    = "v(N): Grand coalition utility",
		[kOutputDistributionIndexMediumCoalition]   = "v(S_med): Medium coalition utility",
		[kOutputDistributionIndexEmptyCoalition]    = "v({}): Empty coalition utility",
		[kOutputDistributionIndexMarginalContrib]   = "v(N)-v(N\\{0}): Marginal contribution of source 0",
		[kOutputDistributionIndexShapleySource0]    = "Shapley value of source 0"
	};
	kOutputVariableTypeIndex    outputVariableTypes[kOutputDistributionIndexMax] = {
		[kOutputDistributionIndexGrandCoalition]    = kOutputVariableTypeDistribution,
		[kOutputDistributionIndexMediumCoalition]   = kOutputVariableTypeDistribution,
		[kOutputDistributionIndexEmptyCoalition]    = kOutputVariableTypeDistribution,
		[kOutputDistributionIndexMarginalContrib]   = kOutputVariableTypeDistribution,
		[kOutputDistributionIndexShapleySource0]    = kOutputVariableTypeDistribution
	};
	const char *                applicationDescription          = "Shapley Coalition Value";
	double *                    monteCarloOutputSamples         = NULL;
	MeanAndVariance             monteCarloOutputMeanAndVariance = { 0 };
	clock_t                     start = 0;
	clock_t                     end;
	double                      cpuTimeUsedInSeconds = 0.0;

	/*
	 *	Get command line arguments.
	 */
	if (getCommandLineArguments(argc, argv, &arguments) != kCommonConstantReturnTypeSuccess)
	{
		return EXIT_FAILURE;
	}

	/*
	 *	Allocate for `monteCarloOutputSamples` if in Monte Carlo mode.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		monteCarloOutputSamples = (double *) checkedMalloc(
			arguments.common.numberOfMonteCarloIterations * sizeof(double),
			__FILE__,
			__LINE__
		);
	}

	const bool isScalarOutputSelected = isSelectedOutputScalar(&arguments.common, outputVariableTypes, kOutputDistributionIndexMax);

	/*
	 *	Start timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		start = clock();
	}

	/*
	 *	Dispatch to the mode-specific kernel. The Monte Carlo loop (when
	 *	applicable) lives inside `calculateOutputMonteCarlo`. UxHw mode runs a
	 *	single distributional evaluation inside `calculateOutputUxHw`.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		calculateOutputMonteCarlo(
			&arguments.kernelParameters,
			arguments.common.outputSelect,
			arguments.common.numberOfMonteCarloIterations,
			outputVariables,
			monteCarloOutputSamples
		);

		/*
		 *	If not doing UxHw version, then approximate the cost of the third phase of
		 *	Monte Carlo (post-processing), by calculating the mean and variance.
		 */
		if (!isScalarOutputSelected)
		{
			monteCarloOutputMeanAndVariance = calculateMeanAndVarianceOfDoubleSamples(
				monteCarloOutputSamples,
				arguments.common.numberOfMonteCarloIterations
			);
			outputVariables[arguments.common.outputSelect] = monteCarloOutputMeanAndVariance.mean;
		}
	}
	else
	{
		calculateOutputUxHw(&arguments.kernelParameters, arguments.common.outputSelect, outputVariables);
	}

	/*
	 *	Stop timing.
	 */
	if (arguments.common.isTimingEnabled)
	{
		end = clock();
		cpuTimeUsedInSeconds = ((double) (end - start)) / CLOCKS_PER_SEC;
	}

	/*
	 *	Print the results (either in JSON or standard output format).
	 *
	 *	With the uncertain type modifier, the shared printers, which take
	 *	plain doubles, would print bare numbers for the UxHw outputs. UxHw
	 *	mode therefore uses the demo's own printers, which keep the outputs
	 *	distributional. Monte Carlo mode keeps the shared printers: there
	 *	the outputs and samples are plain doubles.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		for (size_t ii = 0; ii < kOutputDistributionIndexMax; ii++)
		{
			outputVariablesScalar[ii] = (double) outputVariables[ii];
		}

		if (arguments.common.isOutputJSONMode)
		{
			printJSONFormattedOutput(
				&arguments.common,
				monteCarloOutputSamples,
				outputVariablesScalar,
				outputVariableDescriptions,
				kOutputDistributionIndexMax,
				applicationDescription,
				outputVariableTypes
			);
		}
		else
		{
			printHumanConsumableOutput(
				&arguments.common,
				kOutputDistributionIndexMax,
				outputVariablesScalar,
				outputVariableNames,
				outputVariableDescriptions,
				monteCarloOutputSamples,
				outputVariableTypes
			);
		}
	}
	else if (arguments.common.isOutputJSONMode)
	{
		printJSONFormattedOutputUncertain(
			&arguments.common,
			outputVariables,
			outputVariableDescriptions,
			kOutputDistributionIndexMax,
			applicationDescription
		);
	}
	else
	{
		printHumanConsumableOutputUncertain(
			&arguments.common,
			outputVariables,
			outputVariableDescriptions,
			kOutputDistributionIndexMax
		);
	}

	/*
	 *	Print timing result.
	 */
	if (arguments.common.isTimingEnabled)
	{
		printf("\nCPU time used: %lf seconds\n", cpuTimeUsedInSeconds);
	}

	/*
	 *	Write output data. The argument parser rejects this in Monte Carlo
	 *	mode, so the outputs here are always the UxHw ones.
	 */
	if (arguments.common.isWriteToFileEnabled)
	{
		if (writeOutputDistributionsToCSVUncertain(
				&arguments.common,
				outputVariables,
				outputVariableNames,
				kOutputDistributionIndexMax
		))
		{
			fprintf(stderr, "Error: Could not write to output CSV file \"%s\".\n", arguments.common.outputFilePath);

			return EXIT_FAILURE;
		}
	}

	/*
	 *	Save Monte Carlo outputs in an output file.
	 *	Free dynamically-allocated memory.
	 */
	if (arguments.common.isMonteCarloMode)
	{
		saveMonteCarloDoubleDataToDataDotOutFile(
			monteCarloOutputSamples,
			(uint64_t) (cpuTimeUsedInSeconds * 1000000),
			isScalarOutputSelected ? 1 : arguments.common.numberOfMonteCarloIterations
		);

		free(monteCarloOutputSamples);
	}

	return EXIT_SUCCESS;
}
