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

#include <math.h>
#include <ctype.h>
#include <unistd.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include <errno.h>
#include <uxhw.h>
#include <assert.h>
#include "utilities.h"
#include "common.h"

static const size_t     kDefaultNumSources  = 8;
static const size_t     kDefaultNumCriteria = 5;
static const uint64_t   kDefaultSeed        = 0xBAADF00DCAFEBABEULL;

void
printUsage(void)
{
	fprintf(stderr, "Coalition Value Function v(S) — Monte Carlo vs. UxHw Single-Pass Benchmark\n");
	fprintf(stderr, "\n");
	printCommonUsage();
	fprintf(
		stderr,
		"	[-m, --num-sources <number of information sources: int (Default: %zu)>]\n"
		"	[-n, --num-criteria <number of decision criteria: int (Default: %zu)>]\n"
		"	[-s, --seed <PRNG seed: nonzero uint64 (Default: 0x%llX)>]\n",
		kDefaultNumSources,
		kDefaultNumCriteria,
		(unsigned long long) kDefaultSeed
	);
	fprintf(stderr, "\n");
	fprintf(stderr, "Output selection (-S):\n");
	fprintf(stderr, "	0: v(GrandCoalition)    Grand coalition utility (all sources)\n");
	fprintf(stderr, "	1: v(MediumCoalition)   Medium coalition utility (half sources)\n");
	fprintf(stderr, "	2: v(EmptyCoalition)    Empty coalition utility (prior only)\n");
	fprintf(stderr, "	3: MarginalContrib      Marginal contribution of source 0\n");
	fprintf(stderr, "	4: ShapleySource0       Shapley value of source 0\n");
	fprintf(stderr, "\n");

	return;
}

/**
 *	@brief	Set the default values for the command line arguments.
 *
 *	@param	arguments	: command line arguments pointer.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
static CommonConstantReturnType
setDefaultCommandLineArguments(CommandLineArguments * arguments)
{
	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Older GCC versions have a bug which gives a spurious warning for the C universal zero
	 *	initializer `{0}`. Any workaround makes the code less portable or prevents the common code
	 *	from adding new fields to the `CommonCommandLineArguments` struct. Therefore, we surpress
	 *	this warning.
	 *
	 *	See https://gcc.gnu.org/bugzilla/show_bug.cgi?id=53119.
	 */
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmissing-braces"
	*arguments = (CommandLineArguments) {
		.common             = (CommonCommandLineArguments) { 0 },
		.kernelParameters   = (KernelParameters) {
			.numSources     = kDefaultNumSources,
			.numCriteria    = kDefaultNumCriteria,
			.seed           = kDefaultSeed,
		},
	};
#pragma GCC diagnostic pop

	return kCommonConstantReturnTypeSuccess;
}

CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments)
{
	const char *    numSourcesArg   = NULL;
	const char *    numCriteriaArg  = NULL;
	const char *    seedArg         = NULL;

	if (arguments == NULL)
	{
		fprintf(stderr, "Error: The provided pointer to arguments is NULL.\n");

		return kCommonConstantReturnTypeError;
	}

	if (setDefaultCommandLineArguments(arguments) != kCommonConstantReturnTypeSuccess)
	{
		return kCommonConstantReturnTypeError;
	}

	DemoOption options[] = {
		{ .opt = "m", .optAlternative = "num-sources",  .hasArg = true, .foundArg = &numSourcesArg,  .foundOpt = NULL },
		{ .opt = "n", .optAlternative = "num-criteria", .hasArg = true, .foundArg = &numCriteriaArg, .foundOpt = NULL },
		{ .opt = "s", .optAlternative = "seed",         .hasArg = true, .foundArg = &seedArg,        .foundOpt = NULL },
		{ 0 },
	};

	if (parseArgs(argc, argv, &arguments->common, options) != kCommonConstantReturnTypeSuccess)
	{
		fprintf(stderr, "Error: Parsing command line arguments failed.\n");
		printUsage();

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isHelpEnabled)
	{
		printUsage();

		exit(EXIT_SUCCESS);
	}

	if (arguments->common.isInputFromFileEnabled)
	{
		fprintf(stderr, "Error: Reading inputs from a CSV file is not supported by this demo.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Writing to an output file is not supported in Monte Carlo mode.
	 */
	if (arguments->common.isWriteToFileEnabled && arguments->common.isMonteCarloMode)
	{
		fprintf(stderr, "Error: Writing to an output file is not supported in Monte Carlo mode.\n");

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	If no output is selected, set `outputSelect` to `kOutputDistributionIndexMax`.
	 *	This triggers the demo to compute all outputs.
	 */
	if (!arguments->common.isOutputSelected)
	{
		arguments->common.outputSelect = kOutputDistributionIndexMax;
	}

	/*
	 *	When `outputSelect` is set to `kOutputDistributionIndexMax`, we cannot be
	 *	in Monte Carlo mode.
	 */
	if (arguments->common.outputSelect == kOutputDistributionIndexMax)
	{
		if (arguments->common.isMonteCarloMode)
		{
			fprintf(stderr, "Error: Please select a single output when in Monte Carlo mode.\n");

			return kCommonConstantReturnTypeError;
		}
	}
	/*
	 *	Selected output can never be greater than `kOutputDistributionIndexMax`.
	 */
	else if (arguments->common.outputSelect > kOutputDistributionIndexMax)
	{
		fprintf(stderr, "Error: Wrong output selection.\n");

		return kCommonConstantReturnTypeError;
	}

	if (arguments->common.isVerbose)
	{
		fprintf(stderr, "Warning: Verbose mode not supported. Continuing in non-verbose mode.\n");
	}

	if (numSourcesArg != NULL)
	{
		int numSources;

		if (parseIntChecked(numSourcesArg, &numSources) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: The number of sources must be an integer.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if (numSources < 1 || numSources > 20)
		{
			fprintf(stderr, "Error: The number of sources must be between 1 and 20.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.numSources = (size_t) numSources;
	}

	if (numCriteriaArg != NULL)
	{
		int numCriteria;

		if (parseIntChecked(numCriteriaArg, &numCriteria) != kCommonConstantReturnTypeSuccess)
		{
			fprintf(stderr, "Error: The number of criteria must be an integer.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		if (numCriteria < 1 || numCriteria > 8)
		{
			fprintf(stderr, "Error: The number of criteria must be between 1 and 8.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}

		arguments->kernelParameters.numCriteria = (size_t) numCriteria;
	}

	if (seedArg != NULL)
	{
		char * endptr = NULL;

		errno = 0;
		arguments->kernelParameters.seed = (uint64_t) strtoull(seedArg, &endptr, 0);

		/*
		 *	Reject trailing characters, a sign (`strtoull` would wrap a
		 *	negative value), and a zero seed: the xorshift64
		 *	generator maps zero to zero, so every draw would be zero.
		 */
		if (errno != 0 || endptr == seedArg || *endptr != '\0' || strchr(seedArg, '-') != NULL || arguments->kernelParameters.seed == 0)
		{
			fprintf(stderr, "Error: The PRNG seed must be a nonzero unsigned integer.\n");
			printUsage();

			return kCommonConstantReturnTypeError;
		}
	}

	return kCommonConstantReturnTypeSuccess;
}

/*
 *	Print a string with the JSON escapes for `"` and `\\`. The output
 *	descriptions contain a backslash, as in "v(N)-v(N\\{0})".
 */
static void
printJSONEscapedString(const char * string)
{
	for (const char * cc = string; *cc != '\0'; cc++)
	{
		if ((*cc == '"') || (*cc == '\\'))
		{
			putchar('\\');
		}

		putchar(*cc);
	}

	return;
}

void
printHumanConsumableOutputUncertain(
	CommonCommandLineArguments *    arguments,
	const uncertain double *        outputVariables,
	const char *const *             outputVariableDescriptions,
	size_t                          numberOfOutputVariables)
{
	size_t  lowerBound;
	size_t  upperBound;

	determineIndexRangeOfSelectedOutputs(arguments, numberOfOutputVariables, &lowerBound, &upperBound);

	for (size_t ii = lowerBound; ii < upperBound; ii++)
	{
		/*
		 *	A qualified local, so the value that reaches `printf` is still
		 *	an `uncertain double`.
		 */
		const uncertain double value = outputVariables[ii];

		printf("%s: %" SignaloidUncertainModifier "lf\n", outputVariableDescriptions[ii], value);
	}

	return;
}

void
printJSONFormattedOutputUncertain(
	CommonCommandLineArguments *    arguments,
	const uncertain double *        outputVariables,
	const char *const *             outputVariableDescriptions,
	size_t                          numberOfOutputVariables,
	const char *                    description)
{
	size_t  lowerBound;
	size_t  upperBound;

	determineIndexRangeOfSelectedOutputs(arguments, numberOfOutputVariables, &lowerBound, &upperBound);

	printf("{\n");
	printf("\t\"description\": \"");
	printJSONEscapedString(description);
	printf("\",\n");
	printf("\t\"plots\": [\n");

	for (size_t ii = lowerBound; ii < upperBound; ii++)
	{
		const uncertain double value = outputVariables[ii];

		printf("\t\t{\n");
		printf("\t\t\t\"variableID\": \"outputVariables[%zu]\",\n", ii);
		printf("\t\t\t\"variableSymbol\": \"outputVariables[%zu]\",\n", ii);
		printf("\t\t\t\"variableDescription\": \"");
		printJSONEscapedString(outputVariableDescriptions[ii]);
		printf("\",\n");
		printf("\t\t\t\"values\": [\n");
		printf("\t\t\t\t\"%" SignaloidUncertainModifier "f\"\n", value);
		printf("\t\t\t],\n");
		printf("\t\t\t\"particleValues\": [\n");
		printf("\t\t\t\t% " SignaloidParticleModifier "f\n", (double) value);
		printf("\t\t\t],\n");
		printf("\t\t\t\"meanValues\": [\n");
		printf("\t\t\t\t% " SignaloidParticleModifier "f\n", UxHwDoubleNthMoment(value, 1));
		printf("\t\t\t],\n");
		printf("\t\t\t\"stdDevValues\": [\n");
		printf("\t\t\t\t% " SignaloidParticleModifier "f\n", sqrt(UxHwDoubleNthMoment(value, 2)));
		printf("\t\t\t]\n");
		printf("\t\t}%s\n", ((ii + 1) < upperBound) ? "," : "");
	}

	printf("\t]\n");
	printf("}\n");

	return;
}

CommonConstantReturnType
writeOutputDistributionsToCSVUncertain(
	CommonCommandLineArguments *    arguments,
	const uncertain double *        outputVariables,
	const char *const *             outputVariableNames,
	size_t                          numberOfOutputVariables)
{
	const bool  isStdout    = (strcmp(arguments->outputFilePath, "stdout") == 0);
	FILE *      fp          = isStdout ? stdout : fopen(arguments->outputFilePath, "w");
	size_t      lowerBound;
	size_t      upperBound;
	bool        writeFailed;

	if (fp == NULL)
	{
		fprintf(stderr, "Error: Cannot open the file %s.\n", arguments->outputFilePath);

		return kCommonConstantReturnTypeError;
	}

	/*
	 *	Only the selected outputs are computed, so only they are written.
	 */
	determineIndexRangeOfSelectedOutputs(arguments, numberOfOutputVariables, &lowerBound, &upperBound);

	for (size_t ii = lowerBound; ii < upperBound; ii++)
	{
		fprintf(fp, "%s%s", outputVariableNames[ii], ((ii + 1) < upperBound) ? ", " : "\n");
	}

	for (size_t ii = lowerBound; ii < upperBound; ii++)
	{
		const uncertain double value = outputVariables[ii];

		fprintf(fp, "%" SignaloidUncertainModifier "le%s", value, ((ii + 1) < upperBound) ? ", " : "\n");
	}

	writeFailed = (fflush(fp) != 0) || (ferror(fp) != 0);

	if (!isStdout && (fclose(fp) != 0))
	{
		writeFailed = true;
	}

	return writeFailed ? kCommonConstantReturnTypeError : kCommonConstantReturnTypeSuccess;
}
