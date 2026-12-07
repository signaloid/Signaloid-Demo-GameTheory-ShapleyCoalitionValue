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

#pragma once

#include <stdlib.h>
#include <stdbool.h>
#include <inttypes.h>
#include "common.h"
#include "kernel.h"

/**
 *	@brief	CommandLineArguments — wraps CommonCommandLineArguments plus
 *		benchmark-specific parameters.
 */
typedef struct
{
	CommonCommandLineArguments  common;
	KernelParameters            kernelParameters;
} CommandLineArguments;

/**
 *	@brief	Print out command line usage.
 */
void
printUsage(void);

/**
 *	@brief	Get command line arguments.
 *
 *	@param	argc		: argument count from `main()`.
 *	@param	argv		: argument vector from `main()`.
 *	@param	arguments	: Pointer to struct to store arguments.
 *	@return			: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
CommonConstantReturnType
getCommandLineArguments(int argc, char *  argv[], CommandLineArguments *  arguments);

/**
 *	@brief	Print the selected outputs in the format of `printHumanConsumableOutput`,
 *		keeping them distributional. The shared printer takes plain doubles, so
 *		with the uncertain type modifier on it would print bare numbers.
 *
 *	@param	arguments			: Common command-line arguments.
 *	@param	outputVariables			: Array of `numberOfOutputVariables` outputs.
 *	@param	outputVariableDescriptions	: One description per output.
 *	@param	numberOfOutputVariables		: Number of outputs.
 */
void
printHumanConsumableOutputUncertain(
	CommonCommandLineArguments *    arguments,
	const uncertain double *        outputVariables,
	const char *const *             outputVariableDescriptions,
	size_t                          numberOfOutputVariables);

/**
 *	@brief	Print the selected outputs in the JSON schema of `printJSONFormattedOutput`,
 *		keeping them distributional: `values` holds the distributional encoding and
 *		`stdDevValues` the standard deviation of the distribution.
 *
 *	@param	arguments			: Common command-line arguments.
 *	@param	outputVariables			: Array of `numberOfOutputVariables` outputs.
 *	@param	outputVariableDescriptions	: One description per output.
 *	@param	numberOfOutputVariables		: Number of outputs.
 *	@param	description			: Application description.
 */
void
printJSONFormattedOutputUncertain(
	CommonCommandLineArguments *    arguments,
	const uncertain double *        outputVariables,
	const char *const *             outputVariableDescriptions,
	size_t                          numberOfOutputVariables,
	const char *                    description);

/**
 *	@brief	Write the selected outputs to the CSV file `arguments->outputFilePath`
 *		(or stdout), keeping them distributional. One header row of names and
 *		one row of values, in the format of `writeOutputDoubleDistributionsToCSV`.
 *
 *	@param	arguments		: Common command-line arguments.
 *	@param	outputVariables		: Array of `numberOfOutputVariables` outputs.
 *	@param	outputVariableNames	: One name per output.
 *	@param	numberOfOutputVariables	: Number of outputs.
 *	@return				: `kCommonConstantReturnTypeSuccess` if successful, else `kCommonConstantReturnTypeError`.
 */
CommonConstantReturnType
writeOutputDistributionsToCSVUncertain(
	CommonCommandLineArguments *    arguments,
	const uncertain double *        outputVariables,
	const char *const *             outputVariableNames,
	size_t                          numberOfOutputVariables);
