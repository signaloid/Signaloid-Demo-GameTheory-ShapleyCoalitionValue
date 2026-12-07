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

/*
 *	The uncertain type modifier, spelled so that it costs nothing when absent.
 *
 *	Marking a variable `uncertain double` tells the UxHw transformation pass that
 *	it carries a distribution. Without the modifier the pass has to assume every
 *	`double` might, so ordinary scalar arithmetic, such as the marginal map the
 *	kernel evaluates once per representation point, is routed through the
 *	uncertain-value machinery.
 *
 *	This mirrors the SDK's own `uncertain-datatype.h` rather than deferring to
 *	it, and is guarded so that whichever is reached first wins. Deferring is not
 *	enough on its own: headers that annotate are included from other headers, so
 *	there is no include order in which `<uxhw.h>` is reliably seen first. Keying
 *	off `ENABLE_UNCERTAIN_TYPE_MODIFIER`, which the build passes as a `-D`
 *	flag so it is set before any header is read, is order-independent.
 *
 *	Native builds use the compatibility shim instead of the SDK's headers and
 *	never define the macro, so there the annotation compiles away entirely.
 */
/*
 *	`SignaloidUncertainModifier` is the printf modifier that asks the platform's
 *	stdio for the DISTRIBUTIONAL form of a value, the `<mean>Ux<hex>` encoding.
 *	The SDK defines it as "U", but only when ENABLE_UNCERTAIN_TYPE_MODIFIER is
 *	on, because that is exactly when it becomes necessary: with selective
 *	tracking the compiler treats an unmarked double as an ordinary scalar, so a
 *	plain `%f` prints a bare number. Without the flag every double is
 *	potentially distributional and `%f` already prints the encoding.
 *
 *	Note it is the opposite of `SignaloidParticleModifier`, which is "P" and
 *	tells stdio to IGNORE the distribution and print the point value only.
 *
 *	The native compatibility header defines neither, so give this one an empty
 *	fallback and the same format string then works in both builds.
 */

/*
 *	The SDK defines both of these itself, in include/uxhw.h and
 *	include/uncertain-datatype.h, so on that build every guard below is a
 *	no-op. They are here for the NATIVE build: submodules/compat/uxhw.h
 *	defines SignaloidParticleModifier and neither of these, so without them
 *	`make local` fails on `unknown type name 'uncertain'`.
 *
 *	Deleting this file is the right end state. It needs the two definitions
 *	and an include guard added to submodules/compat/uxhw.h first.
 */
#ifndef SignaloidUncertainModifier
 #define SignaloidUncertainModifier ""
#endif

#ifndef uncertain
 #ifdef ENABLE_UNCERTAIN_TYPE_MODIFIER
  #define uncertain __attribute__((__uncertain))
 #else
  #define uncertain
 #endif
#endif
