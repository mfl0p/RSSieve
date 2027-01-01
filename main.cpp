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
	RSSieve
	Bryan Little, Nov 30 2026

	A GPU adaptation of sr5sieve by Geoffrey Reynolds

	Required minimum OpenCL version is 1.1
	CL_TARGET_OPENCL_VERSION 110 in ocl.h

	Search limits:
	  p   3 <= pmin <= p <= pmax < 2^64 (-p and -P, inclusive)
	  k   1 <= k < 2^31
	  b   2 <= b < 2^31, not a perfect power, the same for every sequence
	  n   1 <= n < 2^31
	  c   +1 or -1, at most MAX_SEQUENCES (512) sequences, each k with each c at most once

	An input file in sr2sieve/sr5sieve ABCD format is required.

*/

#include <unistd.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <getopt.h>
#include <cinttypes>

#include "boinc_api.h"
#include "boinc_opencl.h"
#include "ocl.h"
#include "cl_sieve.h"
#include "log.h"

void help()
{
	printf("\nUsage: rssieve -p <pmin> -P <pmax> -i <input file> [options]\n\n");
	printf("  -p <pmin>   first prime to sieve, at least 3\n");
	printf("  -P <pmax>   last prime to sieve, below 2^64 (the range [pmin, pmax] is inclusive)\n");
	printf("  -i <file>   sr2sieve/sr5sieve ABCD input file, at most %d sequences (each k*b^n+c at most once)\n", MAX_SEQUENCES);
	printf("  -f <file>   factor file (default: psp_sr2sieve.out)\n");
	printf("  -checksum   write the work checksum as the last line of the factor file\n");
	printf("  -v          print the modelled cost of each subsequence modulus Q\n");
	printf("  -s          run the self test (no other arguments needed)\n");
	printf("  -h          print this help\n");
	printf("\nSearch limits (k*b^n+c):\n");
	printf("  p           3 <= pmin <= p <= pmax < 2^64\n");
	printf("  k           1 <= k < 2^31\n");
	printf("  b           2 <= b < 2^31, not a perfect power, the same for every sequence\n");
	printf("  n           1 <= n < 2^31\n");
	printf("  c           +1 or -1\n");
	boinc_finish(EXIT_FAILURE);
}


/* Parse a decimal uint64 with an optional 'e' exponent (1e6, 25e15), returns 0=ok, -1=invalid, -2=out of range.
   Digits only: no sign, no whitespace, no other characters.  The value must be in [lo, hi].  The overflow
   checks are exact, so 18446744073709551615 is accepted and anything above it is out of range; the
   exponent is capped at 19, so the scaling loop is bounded. */
int parse_uint64(uint64_t *result, const char *str,
                 uint64_t lo, uint64_t hi)
{
    if (!str || *str < '0' || *str > '9')
        return -1;

    uint64_t num = 0;

    while (*str >= '0' && *str <= '9') {
        uint64_t digit = *str++ - '0';

        if (num > UINT64_MAX / 10 ||
            (num == UINT64_MAX / 10 &&
             digit > UINT64_MAX % 10))
            return -2;

        num = num * 10 + digit;
    }

    if (*str == 'e' || *str == 'E') {
        ++str;

        if (*str < '0' || *str > '9')
            return -1;

        unsigned int exp = 0;

        while (*str >= '0' && *str <= '9') {
            exp = exp * 10 + (*str++ - '0');

            if (exp > 19)
                return -2;
        }

        while (exp--) {
            if (num > UINT64_MAX / 10)
                return -2;

            num *= 10;
        }
    }

    if (*str != '\0')
        return -1;

    if (num < lo || num > hi)
        return -2;

    *result = num;
    return 0;
}


/* Full command line parser from string */
// stop on a bad command line: the message on stderr, and with the -h hint on stdout
static void arg_error(const char *what, const char *opt, const char *value)
{
    if (value) {
        fprintf(stderr, "Error: %s for %s: %s\n", what, opt, value);
        printf("Error: %s for %s: %s (use -h for help)\n", what, opt, value);
    } else {
        fprintf(stderr, "Error: %s for %s\n", what, opt);
        printf("Error: %s for %s (use -h for help)\n", what, opt);
    }
    exit(EXIT_FAILURE);
}

// the value after an option, or NULL if there is none (the end, or the next option)
static char *option_value(void)
{
    char *v = strtok(NULL, " \t");
    return (v && v[0] != '-') ? v : NULL;
}

void parse_cmdline_string(const char *cmdline, workStatus *st, searchData *sd)
{
    if (!cmdline || !st || !sd) return;

    char buf[8192];
    if (strlen(cmdline) >= sizeof(buf)) {
        fprintf(stderr, "Error: command line too long\n");
        printf("Error: command line too long\n");
        exit(EXIT_FAILURE);
    }
    strcpy(buf, cmdline);

    // An option that needs a value stops with an error if the value is missing or invalid.  Unknown
    // arguments only print a warning: a BOINC client or app_info.xml can add its own (such as
    // --device N, read by boinc_get_opencl_ids).
    char *token = strtok(buf, " \t");
    while (token) {
        if (strcmp(token, "-p") == 0 || strcmp(token, "-P") == 0) {
            const bool lo = (token[1] == 'p');
            char *v = strtok(NULL, " \t");
            if (!v) arg_error("missing value", lo ? "-p" : "-P", NULL);
            if (parse_uint64(lo ? &st->pmin : &st->pmax, v, 3, 0xFFFFFFFFFFFFFFFFULL) != 0)
                arg_error("invalid value", lo ? "-p" : "-P", v);
        }
        else if (strcmp(token, "-i") == 0 || strcmp(token, "-f") == 0) {
            const bool in = (token[1] == 'i');
            char *v = option_value();
            if (!v) arg_error("missing file name", in ? "-i" : "-f", NULL);
            char *copy = strdup(v);
            if (!copy) {
                fprintf(stderr, "Error: out of memory (file name)\n");
                printf("Error: out of memory (file name)\n");
                exit(EXIT_FAILURE);
            }
            if (in) sd->input_file = copy; else sd->factor_file = copy;
        }
        else if (strcmp(token, "-v") == 0) {
            sd->verbose = true;
        }
        else if (strcmp(token, "-checksum") == 0) {
            sd->write_checksum = true;
        }
        else if (strcmp(token, "-s") == 0) {
            sd->test = true;
        }
        else if (strcmp(token, "-h") == 0) {
		help();
        }
        else if (strcmp(token, "--device") == 0) {
            // BOINC's GPU number, read by boinc_get_opencl_ids.  The next token is only taken if it
            // is a number, so a missing number cannot swallow another option.
            char *v = strtok(NULL, " \t");
            uint64_t dev;
            if (!v || parse_uint64(&dev, v, 0, 0xFFFFFFFFULL) != 0) {
                fprintf(stderr, "Warning: --device without a device number\n");
                printf("Warning: --device without a device number\n");
                token = v;              // not consumed: parse it as the next argument
                continue;
            }
        }
        else {
            fprintf(stderr, "Warning: unknown argument ignored: %s\n", token);
            printf("Warning: unknown argument ignored: %s (use -h for help)\n", token);
        }
        token = strtok(NULL, " \t");
    }
}

/* Join argc/argv into a single string with spaces */
char* join_argv(int argc, char *argv[])
{
    if (argc <= 0) return NULL;

    // Estimate required buffer size
    size_t total = 1;
    for (int i = 1; i < argc; i++)
        total += strlen(argv[i]) + 1; // +1 for space or null terminator

    char *cmdline = (char *)malloc(total);
    if (!cmdline) return NULL;

    cmdline[0] = '\0';

    for (int i = 1; i < argc; i++) {
        strcat(cmdline, argv[i]);
        if (i < argc - 1) strcat(cmdline, " ");
    }

    return cmdline; // must free later
}


int main(int argc, char *argv[])
{
	oclDevice hardware = {};
	searchData sd = {};
	sd.program_start = std::chrono::steady_clock::now();	// initialization time is measured from here
	sd.write_state_a_next = true;
	workStatus st = {};

	sd.numresults = 10000000;

        // Initialize BOINC
        BOINC_OPTIONS options;
        boinc_options_defaults(options);
        options.normal_thread_priority = true;
        boinc_init_options(&options);

	msg("RSSieve %s.%s an OpenCL sieve for k*b^n+-1\n", VERSION_MAJOR, VERSION_MINOR);
	msg("Copyright 2027 Bryan Little GPL 3.0+\n");
	msg("Built " __DATE__ " with GCC " __VERSION__ "\n");

	// command line, for diagnostics
	msg_err("Command line:");
	for (int i = 0; i < argc; i++)
		msg_err(" %s", argv[i]);
	msg_err("\n");

	char *cmdline = join_argv(argc, argv);
	if (!cmdline) {
		fprintf(stderr, "Error: out of memory (command line)\n");
		printf("Error: out of memory (command line)\n");
		return 1;
	}

	// hack to work around invalid args when running under app_info
//	printf("%s\n",cmdline);
	parse_cmdline_string(cmdline, &st, &sd);
	free(cmdline);


	cl_platform_id platform = 0;
	cl_device_id device = 0;
	cl_context ctx;
	cl_command_queue queue;
	cl_int err = 0;

	int retval = 0;
	retval = boinc_get_opencl_ids(argc, argv, 0, &device, &platform);
	if (retval) {
		if(boinc_is_standalone()){
			msg("No BOINC init_data.xml: using OpenCL device 0\n");

			ocl_check(clGetPlatformIDs(1, &platform, NULL), "clGetPlatformIDs");
			ocl_check(clGetDeviceIDs(platform, CL_DEVICE_TYPE_GPU, 1, &device, NULL), "clGetDeviceIDs (looking for an OpenCL GPU)");
		}
		else{
			fprintf(stderr, "Error: boinc_get_opencl_ids failed (%d)\n", retval );
			printf("Error: boinc_get_opencl_ids failed (%d)\n", retval );
			exit(EXIT_FAILURE);
		}
	}

	cl_context_properties cps[3] = { CL_CONTEXT_PLATFORM, (cl_context_properties)platform, 0 };

	ctx = clCreateContext(cps, 1, &device, NULL, NULL, &err);
	ocl_check(err, "clCreateContext");

	// OpenCL v2.0
	//cl_queue_properties qp[] = { CL_QUEUE_PROPERTIES, CL_QUEUE_PROFILING_ENABLE, 0 };
	//queue = clCreateCommandQueueWithProperties(ctx, device, qp, &err);

	queue = clCreateCommandQueue(ctx, device, CL_QUEUE_PROFILING_ENABLE, &err);
	ocl_check(err, "clCreateCommandQueue");

	hardware.platform = platform;
	hardware.device = device;
	hardware.queue = queue;
	hardware.context = ctx;

 	char device_name[1024];
 	char device_vend[1024];
 	char device_driver[1024];
	cl_uint CUs;
	cl_ulong LMS = 0;
	cl_ulong max_alloc = 0;

	ocl_check(clGetDeviceInfo(device, CL_DEVICE_NAME, sizeof(device_name), &device_name, NULL), "clGetDeviceInfo (CL_DEVICE_NAME)");
	ocl_check(clGetDeviceInfo(device, CL_DEVICE_VENDOR, sizeof(device_vend), &device_vend, NULL), "clGetDeviceInfo (CL_DEVICE_VENDOR)");
	ocl_check(clGetDeviceInfo(device, CL_DRIVER_VERSION, sizeof(device_driver), &device_driver, NULL), "clGetDeviceInfo (CL_DRIVER_VERSION)");
	ocl_check(clGetDeviceInfo(device, CL_DEVICE_MAX_COMPUTE_UNITS, sizeof(cl_uint), &CUs, NULL), "clGetDeviceInfo (CL_DEVICE_MAX_COMPUTE_UNITS)");
	ocl_check(clGetDeviceInfo(device, CL_DEVICE_LOCAL_MEM_SIZE, sizeof(cl_ulong), &LMS, NULL), "clGetDeviceInfo (CL_DEVICE_LOCAL_MEM_SIZE)");
	ocl_check(clGetDeviceInfo(device, CL_DEVICE_MAX_MEM_ALLOC_SIZE, sizeof(cl_ulong), &max_alloc, NULL), "clGetDeviceInfo (CL_DEVICE_MAX_MEM_ALLOC_SIZE)");

	msg("\nDevice\n");
	msg("  Name               %s\n", device_name);
	msg("  Vendor             %s\n", device_vend);
	msg("  Driver             %s\n", device_driver);
	msg("  Compute units      %u\n", CUs);
	msg("  Local memory       %u bytes\n", (uint32_t)LMS);
	msg("  Largest allocation %" PRIu64 " MB\n", (uint64_t)max_alloc >> 20);

	sd.computeunits = (uint32_t)CUs;
	// local memory budget per work-group: the device limit, capped at MAX_LOCAL_MEM on every GPU
	sd.lmemsize = (LMS < (cl_ulong)MAX_LOCAL_MEM) ? (uint32_t)LMS : (uint32_t)MAX_LOCAL_MEM;
	sd.maxalloc = (uint64_t)max_alloc;

	char intel_s[] = "Intel";
	char arc_s[] = "Arc";
	char nvidia_s[] = "NVIDIA";

	if(strstr((char*)device_vend, (char*)nvidia_s) != NULL){
		sd.nvidia = true;
	}
	else if( strstr((char*)device_vend, (char*)intel_s) != NULL ){
		if( strstr((char*)device_name, (char*)arc_s) != NULL ){
			sd.computeunits /= 10; // Arc
		}
		else{
			sd.computeunits /= 20; // IGP?
		}
	}

	if(!sd.computeunits) sd.computeunits++;

	if(sd.test){
		run_test(hardware, st, sd);
	}
	else{
		cl_sieve(hardware, st, sd);
	}

        ocl_release_device(hardware);

	boinc_finish(EXIT_SUCCESS);

	return 0;
}

