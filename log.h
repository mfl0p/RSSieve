/*
	Copyright (C) 2027 Bryan Little

	This file is part of RSSieve.

	RSSieve is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	RSSieve is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with RSSieve.  If not, see <https://www.gnu.org/licenses/>.
*/

/*

	log.h - console and stderr.txt output

	msg()      an informational line, to stdout and stderr (stderr.txt under BOINC)
	msg_out()  stdout only (the progress bar, the checksum: it is not written to stderr)
	msg_err()  stderr only (the command line)

	Error and warning messages are written with fprintf/printf directly, always as
	"Error: ..." or "Warning: ...", and are never suppressed.  g_quiet turns off the three
	functions above: the self test sets it while it runs its sieves, and prints its own report.

*/

#ifndef RSSIEVE_LOG_H
#define RSSIEVE_LOG_H

#include <cstdio>
#include <cstdarg>

inline bool g_quiet = false;

#if defined(__MINGW32__) && defined(__MINGW_PRINTF_FORMAT)
// MinGW: plain "printf" here means the msvcrt rules, which reject %zu.  libstdc++ turns on
// __USE_MINGW_ANSI_STDIO, so vprintf/vfprintf below are the C99 versions; check against
// whichever rules stdio is actually using (gnu_printf with ANSI stdio, ms_printf without).
#define LOG_FORMAT __attribute__((format(__MINGW_PRINTF_FORMAT, 1, 2)))
#elif defined(__GNUC__)
#define LOG_FORMAT __attribute__((format(printf, 1, 2)))
#else
#define LOG_FORMAT
#endif

LOG_FORMAT inline void msg(const char *fmt, ...){
	if(g_quiet) return;
	va_list a;
	va_start(a, fmt);
	vprintf(fmt, a);
	va_end(a);
	va_start(a, fmt);
	vfprintf(stderr, fmt, a);
	va_end(a);
}

LOG_FORMAT inline void msg_out(const char *fmt, ...){
	if(g_quiet) return;
	va_list a;
	va_start(a, fmt);
	vprintf(fmt, a);
	va_end(a);
}

LOG_FORMAT inline void msg_err(const char *fmt, ...){
	if(g_quiet) return;
	va_list a;
	va_start(a, fmt);
	vfprintf(stderr, fmt, a);
	va_end(a);
}

#endif
