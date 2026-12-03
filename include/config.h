/*************************************************************************

	CONFIG.H - Platform configuration for OpenPave.org code.

	The contents of this file are subject to the Academic Development
	and Distribution License Version 1.0 (the "License"); you may not
	use this file except in compliance with the License.  You should
	have received a copy of the License with this file.  If you did not
	then please contact whoever distributed this file too you, since
	they may be in violation of the License, and this may affect your
	rights under the License.

	Software distributed under the License is distributed on an "AS IS"
	basis, WITHOUT WARRANTY OF ANY KIND, either express or implied. See
	the License for the specific language governing rights and
	limitations under the License.

	Purpose:
		This header must be included before anything else in every
		source file, normally by forcing it from the compiler command
		line (-include config.h or -FIconfig.h).  It is not generated:
		everything is worked out from the compiler's predefined macros,
		so any build system can use the sources with only this include
		directory and the forced include.

		The build can define DEBUG to get a debugging build, and
		BUILD_DLL when compiling the code that goes into libop.

*************************************************************************/

#pragma once
#ifndef __CONFIG_H
#define __CONFIG_H

#ifdef __cplusplus
# define BEGIN_C_DECLS  extern "C" {
# define END_C_DECLS    }
#else
# define BEGIN_C_DECLS
# define END_C_DECLS
#endif

#define OP_VERSION_MAJOR 1
#define OP_VERSION_MINOR 0
#define OP_VERSION_MICRO 0

#define OP_VERSION_STRING "1.0.0"

#define OP_VERSION_ENCODE(major, minor, micro) (((major)*10000)+((minor)*100)+(micro))

#define OP_VERSION OP_VERSION_ENCODE(OP_VERSION_MAJOR,OP_VERSION_MINOR,OP_VERSION_MICRO)

#define BUILD

/*
 * Platform.  XP_PC is native Windows, XP_UNIX is everything else
 * (including Emscripten), and DARWIN is added for Apple systems.
 */
#if defined(_WIN32) && !defined(__CYGWIN__)
#define XP_PC
#else
#define XP_UNIX
#if defined(__APPLE__)
#define DARWIN
#endif
#endif

/*
 * Compiler and C library features.
 */
#if defined(_MSC_VER)
#if !defined(_CRT_SECURE_NO_WARNINGS)
#define _CRT_SECURE_NO_WARNINGS
#endif
#if !defined(_CRT_NONSTDC_NO_WARNINGS)
#define _CRT_NONSTDC_NO_WARNINGS
#endif
#endif

/* MSVC and Intel contract a*b+c themselves, so we must avoid fma(). */
#if defined(_MSC_VER) || defined(__INTEL_COMPILER)
#define NO_FMA
#endif

/* random() is POSIX, so everything except native Windows has it. */
#if defined(XP_UNIX)
#define HAVE_RANDOM
#endif

#if defined(__GNUC__) && __GNUC__ >= 4
#define GCC_VISIBILITY
#endif

#if !defined(__GNUC__)
#define __attribute__(x)
#define __builtin_expect(exp,c)
#endif

#define OP_PRINTF(n,m)    __attribute__ ((__format__(__printf__,n,m)))
#define OP_LIKELY(expr)   __builtin_expect(!!(expr),1)
#define OP_UNLIKELY(expr) __builtin_expect(!!(expr),0)
#define OP_EXPECT(expr,v) __builtin_expect(expr,v)

#if defined(WIN32) || defined(_MSC_VER) || defined(__CYGWIN__)
#ifdef BUILD_DLL
#define OP_EXPORT         __declspec(dllexport) __stdcall
#else
#define OP_EXPORT         __declspec(dllimport) __stdcall
#endif
#define OP_HIDDEN
#else
#if defined(GCC_VISIBILITY) && !defined(__sun)
#define OP_EXPORT         __attribute__ ((visibility("default")))
#define OP_HIDDEN         __attribute__ ((visibility("hidden")))
#elif defined(__SUNPRO_C) && (__SUNPRO_C >= 0x550)
#define OP_EXPORT
#define OP_HIDDEN         __hidden
#else
#define OP_EXPORT
#define OP_HIDDEN
#endif
#endif

#if defined(DEBUG)
#define NO_METAPROGS
#endif

#if defined(_MSC_VER)
#pragma warning(disable: 4227)
#endif

#endif // CONFIG_H
