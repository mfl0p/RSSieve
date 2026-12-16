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
	ocl.cpp - a small OpenCL interface for RSSieve (see ocl.h)
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ocl.h"

const char *ocl_error_name(cl_int err){
	// by value, so newer codes have a name even where the headers hide them (CL_TARGET_OPENCL_VERSION 110)
	switch(err){
		case 0: return "CL_SUCCESS";
		case -1: return "CL_DEVICE_NOT_FOUND";
		case -2: return "CL_DEVICE_NOT_AVAILABLE";
		case -3: return "CL_COMPILER_NOT_AVAILABLE";
		case -4: return "CL_MEM_OBJECT_ALLOCATION_FAILURE";
		case -5: return "CL_OUT_OF_RESOURCES";
		case -6: return "CL_OUT_OF_HOST_MEMORY";
		case -7: return "CL_PROFILING_INFO_NOT_AVAILABLE";
		case -8: return "CL_MEM_COPY_OVERLAP";
		case -9: return "CL_IMAGE_FORMAT_MISMATCH";
		case -10: return "CL_IMAGE_FORMAT_NOT_SUPPORTED";
		case -11: return "CL_BUILD_PROGRAM_FAILURE";
		case -12: return "CL_MAP_FAILURE";
		case -13: return "CL_MISALIGNED_SUB_BUFFER_OFFSET";
		case -14: return "CL_EXEC_STATUS_ERROR_FOR_EVENTS_IN_WAIT_LIST";
		case -15: return "CL_COMPILE_PROGRAM_FAILURE";
		case -16: return "CL_LINKER_NOT_AVAILABLE";
		case -17: return "CL_LINK_PROGRAM_FAILURE";
		case -18: return "CL_DEVICE_PARTITION_FAILED";
		case -19: return "CL_KERNEL_ARG_INFO_NOT_AVAILABLE";
		case -30: return "CL_INVALID_VALUE";
		case -31: return "CL_INVALID_DEVICE_TYPE";
		case -32: return "CL_INVALID_PLATFORM";
		case -33: return "CL_INVALID_DEVICE";
		case -34: return "CL_INVALID_CONTEXT";
		case -35: return "CL_INVALID_QUEUE_PROPERTIES";
		case -36: return "CL_INVALID_COMMAND_QUEUE";
		case -37: return "CL_INVALID_HOST_PTR";
		case -38: return "CL_INVALID_MEM_OBJECT";
		case -39: return "CL_INVALID_IMAGE_FORMAT_DESCRIPTOR";
		case -40: return "CL_INVALID_IMAGE_SIZE";
		case -41: return "CL_INVALID_SAMPLER";
		case -42: return "CL_INVALID_BINARY";
		case -43: return "CL_INVALID_BUILD_OPTIONS";
		case -44: return "CL_INVALID_PROGRAM";
		case -45: return "CL_INVALID_PROGRAM_EXECUTABLE";
		case -46: return "CL_INVALID_KERNEL_NAME";
		case -47: return "CL_INVALID_KERNEL_DEFINITION";
		case -48: return "CL_INVALID_KERNEL";
		case -49: return "CL_INVALID_ARG_INDEX";
		case -50: return "CL_INVALID_ARG_VALUE";
		case -51: return "CL_INVALID_ARG_SIZE";
		case -52: return "CL_INVALID_KERNEL_ARGS";
		case -53: return "CL_INVALID_WORK_DIMENSION";
		case -54: return "CL_INVALID_WORK_GROUP_SIZE";
		case -55: return "CL_INVALID_WORK_ITEM_SIZE";
		case -56: return "CL_INVALID_GLOBAL_OFFSET";
		case -57: return "CL_INVALID_EVENT_WAIT_LIST";
		case -58: return "CL_INVALID_EVENT";
		case -59: return "CL_INVALID_OPERATION";
		case -60: return "CL_INVALID_GL_OBJECT";
		case -61: return "CL_INVALID_BUFFER_SIZE";
		case -62: return "CL_INVALID_MIP_LEVEL";
		case -63: return "CL_INVALID_GLOBAL_WORK_SIZE";
		case -64: return "CL_INVALID_PROPERTY";
		case -65: return "CL_INVALID_IMAGE_DESCRIPTOR";
		case -66: return "CL_INVALID_COMPILER_OPTIONS";
		case -67: return "CL_INVALID_LINKER_OPTIONS";
		case -68: return "CL_INVALID_DEVICE_PARTITION_COUNT";
		case -69: return "CL_INVALID_PIPE_SIZE";
		case -70: return "CL_INVALID_DEVICE_QUEUE";
		case -1001: return "CL_PLATFORM_NOT_FOUND_KHR";
		case -9999: return "NVIDIA: illegal read or write to a buffer";
		default: return "unknown OpenCL error";
	}
}

void ocl_fail(const char *what, cl_int err){
	printf("Error: %s failed: %s (%d)\n", what, ocl_error_name(err), err);
	fprintf(stderr, "Error: %s failed: %s (%d)\n", what, ocl_error_name(err), err);
	fflush(stdout);
	exit(EXIT_FAILURE);
}

// "clEnqueueNDRangeKernel (giant)": the OpenCL call and the object it was for, for error messages
static const char *what_for(char *buf, size_t size, const char *call, const char *name){
	snprintf(buf, size, "%s (%s)", call, name);
	return buf;
}

// kernel k.name of the built program k.program, and its largest local size
static void create_kernel(const oclDevice &dev, oclKernel &k){
	char what[128];
	cl_int err;
	k.kernel = clCreateKernel(k.program, k.name, &err);
	ocl_check(err, what_for(what, sizeof(what), "clCreateKernel", k.name));
	err = clGetKernelWorkGroupInfo(k.kernel, dev.device, CL_KERNEL_WORK_GROUP_SIZE, sizeof(size_t), &k.local_size, NULL);
	ocl_check(err, what_for(what, sizeof(what), "clGetKernelWorkGroupInfo (CL_KERNEL_WORK_GROUP_SIZE)", k.name));
	if(k.local_size == 0) k.local_size = 1;
	k.global_size = k.local_size;
}

oclKernel ocl_build(const oclDevice &dev, const char *name, const char *options, const char *src, const char *src2){
	oclKernel k;
	memset(&k, 0, sizeof(k));
	snprintf(k.name, sizeof(k.name), "%s", name);
	char what[128];
	cl_int err;

	const char *sources[2] = { src, src2 };
	k.program = clCreateProgramWithSource(dev.context, src2 ? 2 : 1, sources, NULL, &err);
	ocl_check(err, what_for(what, sizeof(what), "clCreateProgramWithSource", name));

	err = clBuildProgram(k.program, 1, &dev.device, options, NULL, NULL);
	if(err != CL_SUCCESS){
		// the whole build log, to stdout and stderr
		size_t log_size = 0;
		clGetProgramBuildInfo(k.program, dev.device, CL_PROGRAM_BUILD_LOG, 0, NULL, &log_size);
		char *log = (char *)malloc(log_size + 1);
		if(log){
			if(clGetProgramBuildInfo(k.program, dev.device, CL_PROGRAM_BUILD_LOG, log_size, log, NULL) != CL_SUCCESS) log_size = 0;
			log[log_size] = '\0';
			printf("Build log for %s (options: %s):\n%s\n", name, options ? options : "", log);
			fprintf(stderr, "Build log for %s (options: %s):\n%s\n", name, options ? options : "", log);
			free(log);
		}
		ocl_fail(what_for(what, sizeof(what), "clBuildProgram", name), err);
	}

	// the program's first kernel (it already holds the program's reference)
	create_kernel(dev, k);
	return k;
}

oclKernel ocl_kernel(const oclDevice &dev, const oclKernel &built, const char *name){
	oclKernel k;
	memset(&k, 0, sizeof(k));
	snprintf(k.name, sizeof(k.name), "%s", name);
	char what[128];
	k.program = built.program;
	ocl_check(clRetainProgram(k.program), what_for(what, sizeof(what), "clRetainProgram", name));
	create_kernel(dev, k);
	return k;
}

void ocl_release(oclKernel &k){
	if(k.kernel) clReleaseKernel(k.kernel);
	if(k.program) clReleaseProgram(k.program);
	k.kernel = NULL;
	k.program = NULL;
}

void ocl_set_global(oclKernel &k, uint64_t work_items){
	const uint64_t ls = k.local_size;
	uint64_t groups = (work_items + ls - 1) / ls;
	if(groups == 0) groups = 1;
	k.global_size = (size_t)(groups * ls);
}

uint64_t ocl_kernel_local_mem(const oclDevice &dev, const oclKernel &k){
	char what[128];
	cl_ulong lm = 0;
	const cl_int err = clGetKernelWorkGroupInfo(k.kernel, dev.device, CL_KERNEL_LOCAL_MEM_SIZE, sizeof(cl_ulong), &lm, NULL);
	ocl_check(err, what_for(what, sizeof(what), "clGetKernelWorkGroupInfo (CL_KERNEL_LOCAL_MEM_SIZE)", k.name));
	return (uint64_t)lm;
}

void ocl_arg(const oclKernel &k, cl_uint index, size_t size, const void *value){
	const cl_int err = clSetKernelArg(k.kernel, index, size, value);
	if(err != CL_SUCCESS){
		char what[128];
		snprintf(what, sizeof(what), "clSetKernelArg (%s, argument %u)", k.name, index);
		ocl_fail(what, err);
	}
}

void ocl_run(const oclDevice &dev, const oclKernel &k){
	char what[128];
	const cl_int err = clEnqueueNDRangeKernel(dev.queue, k.kernel, 1, NULL, &k.global_size, &k.local_size, 0, NULL, NULL);
	ocl_check(err, what_for(what, sizeof(what), "clEnqueueNDRangeKernel", k.name));
}

double ocl_run_timed(const oclDevice &dev, const oclKernel &k){
	char what[128];
	cl_event ev;
	cl_int err = clEnqueueNDRangeKernel(dev.queue, k.kernel, 1, NULL, &k.global_size, &k.local_size, 0, NULL, &ev);
	ocl_check(err, what_for(what, sizeof(what), "clEnqueueNDRangeKernel", k.name));
	ocl_check(clWaitForEvents(1, &ev), what_for(what, sizeof(what), "clWaitForEvents", k.name));
	cl_ulong start = 0, end = 0;
	ocl_check(clGetEventProfilingInfo(ev, CL_PROFILING_COMMAND_START, sizeof(start), &start, NULL), "clGetEventProfilingInfo");
	ocl_check(clGetEventProfilingInfo(ev, CL_PROFILING_COMMAND_END, sizeof(end), &end, NULL), "clGetEventProfilingInfo");
	clReleaseEvent(ev);
	return (double)(end - start) / 1000000.0;
}

cl_mem ocl_alloc(const oclDevice &dev, size_t bytes, cl_mem_flags flags, const char *name){
	cl_int err;
	cl_mem m = clCreateBuffer(dev.context, flags, bytes ? bytes : 1, NULL, &err);
	if(err != CL_SUCCESS){
		char what[128];
		snprintf(what, sizeof(what), "allocating the GPU buffer %s (%zu bytes)", name, bytes);
		ocl_fail(what, err);
	}
	return m;
}

void ocl_free(cl_mem &buffer){
	if(buffer) clReleaseMemObject(buffer);
	buffer = NULL;
}

void ocl_write(const oclDevice &dev, cl_mem buffer, size_t bytes, const void *host, bool blocking){
	const cl_int err = clEnqueueWriteBuffer(dev.queue, buffer, blocking ? CL_TRUE : CL_FALSE, 0, bytes, host, 0, NULL, NULL);
	ocl_check(err, "clEnqueueWriteBuffer");
}

void ocl_read(const oclDevice &dev, cl_mem buffer, size_t bytes, void *host, bool blocking){
	const cl_int err = clEnqueueReadBuffer(dev.queue, buffer, blocking ? CL_TRUE : CL_FALSE, 0, bytes, host, 0, NULL, NULL);
	ocl_check(err, "clEnqueueReadBuffer");
}

cl_event ocl_read_event(const oclDevice &dev, cl_mem buffer, size_t bytes, void *host){
	cl_event ev;
	const cl_int err = clEnqueueReadBuffer(dev.queue, buffer, CL_FALSE, 0, bytes, host, 0, NULL, &ev);
	ocl_check(err, "clEnqueueReadBuffer");
	return ev;
}

cl_event ocl_marker_event(const oclDevice &dev){
	cl_event ev;
	// OpenCL 1.1 marker (CL_TARGET_OPENCL_VERSION 110): completes when every command queued before it has
	const cl_int err = clEnqueueMarker(dev.queue, &ev);
	ocl_check(err, "clEnqueueMarker");
	return ev;
}

void ocl_release_device(oclDevice &dev){
	if(dev.queue) clReleaseCommandQueue(dev.queue);
	if(dev.context) clReleaseContext(dev.context);
	dev.queue = NULL;
	dev.context = NULL;
}
