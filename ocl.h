/*
	Copyright (C) 2026 Bryan Little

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
	ocl.h - a small OpenCL interface for RSSieve

	One device and one in-order command queue (oclDevice), kernels built from source (oclKernel),
	buffers as plain cl_mem.  Every function checks its OpenCL calls: a failure prints
	"Error: <what> failed: <CL error name> (<code>)" to stdout and stderr and stops the program, so
	the caller never continues with a kernel that was not built or queued, or a buffer that was not
	allocated, read or written.

	Kernels run as a 1-D NDRange: global_size work-items in work-groups of local_size.
	ocl_build sets local_size to the largest the driver allows for the kernel
	(CL_KERNEL_WORK_GROUP_SIZE); the caller may lower it before ocl_set_global.

	The program needs OpenCL 1.1.
*/
#ifndef RSSIEVE_OCL_H
#define RSSIEVE_OCL_H

#define CL_TARGET_OPENCL_VERSION 110

#include <stdint.h>
#include <stddef.h>
#ifdef __APPLE__
#include <OpenCL/opencl.h>
#else
#include "cl.h"
#endif

// the device the program runs on (main.cpp creates the context and the queue)
typedef struct {
	cl_platform_id platform;
	cl_device_id device;
	cl_context context;
	cl_command_queue queue;
} oclDevice;

// a kernel and the program it was built from
typedef struct {
	cl_program program;
	cl_kernel kernel;
	char name[64];
	size_t global_size;	// work-items per launch (ocl_set_global)
	size_t local_size;	// work-items per work-group
} oclKernel;

// name of an OpenCL error code ("CL_OUT_OF_RESOURCES"), or "unknown OpenCL error"
const char *ocl_error_name(cl_int err);

// print "Error: <what> failed: <name> (<code>)" to stdout and stderr and exit with EXIT_FAILURE
[[noreturn]] void ocl_fail(const char *what, cl_int err);

// stop with ocl_fail if err is not CL_SUCCESS
inline void ocl_check(cl_int err, const char *what){ if(err != CL_SUCCESS) ocl_fail(what, err); }

// Build kernel 'name' from source (src2, if given, is appended to src: e.g. common code + kernel).
// options are the compiler options (-D defines), or NULL.  A build error prints the build log and stops.
oclKernel ocl_build(const oclDevice &dev, const char *name, const char *options, const char *src, const char *src2 = NULL);
// Another kernel of the program 'built' was built from, without compiling it again.  Each kernel
// holds its own reference to the program, so every kernel is released with ocl_release.
oclKernel ocl_kernel(const oclDevice &dev, const oclKernel &built, const char *name);
void ocl_release(oclKernel &k);

// global_size = work_items rounded up to a whole number of work-groups (at least one)
void ocl_set_global(oclKernel &k, uint64_t work_items);

// local memory the built kernel uses per work-group (CL_KERNEL_LOCAL_MEM_SIZE)
uint64_t ocl_kernel_local_mem(const oclDevice &dev, const oclKernel &k);

// kernel argument 'index': ocl_arg(k, 0, d_buffer), ocl_arg(k, 1, some_uint64), ...
void ocl_arg(const oclKernel &k, cl_uint index, size_t size, const void *value);
template<class T> inline void ocl_arg(const oclKernel &k, cl_uint index, const T &value){ ocl_arg(k, index, sizeof(T), &value); }

// queue a launch of k (global_size work-items)
void ocl_run(const oclDevice &dev, const oclKernel &k);
// queue a launch, wait for it and return its run time in ms (the queue needs CL_QUEUE_PROFILING_ENABLE)
double ocl_run_timed(const oclDevice &dev, const oclKernel &k);

// buffers.  'name' is only used in the error message.
cl_mem ocl_alloc(const oclDevice &dev, size_t bytes, cl_mem_flags flags, const char *name);
void ocl_free(cl_mem &buffer);		// releases it (if not NULL) and sets it to NULL

// copy between host and device memory.  blocking = false only queues the copy: the host memory
// must stay valid, and (for a read) is not filled, until a later wait on the queue.
void ocl_write(const oclDevice &dev, cl_mem buffer, size_t bytes, const void *host, bool blocking = true);
void ocl_read(const oclDevice &dev, cl_mem buffer, size_t bytes, void *host, bool blocking = true);
// queue a read and return its event (the caller waits on it and releases it)
cl_event ocl_read_event(const oclDevice &dev, cl_mem buffer, size_t bytes, void *host);
// queue a marker and return its event (the caller waits on it and releases it)
cl_event ocl_marker_event(const oclDevice &dev);

// release the queue and the context
void ocl_release_device(oclDevice &dev);

#endif
