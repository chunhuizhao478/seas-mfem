// k3_shmem_probe.cu: wave plan rev7, phase K3, risk test "a GB200 block can
// opt in to more than 48 KB of dynamic shared memory".
//
// Prints, for device 0, the shared memory a block gets without opt-in
// (cudaDevAttrMaxSharedMemoryPerBlock) and with it
// (cudaDevAttrMaxSharedMemoryPerBlockOptin), then launches a kernel with
// BYTES of dynamic shared memory (default 51264: the team block of one
// element at p = 6 with Kelvin-Voigt, sipg_mf::Team<6>::Bytes(2, 1)) and
// THREADS threads per block (default 390, Team<6>::TX), after
// cudaFuncSetAttribute(kernel, cudaFuncAttributeMaxDynamicSharedMemorySize,
// BYTES).  Every thread writes its share of the block's shared array, and
// thread 0 sums the array after a barrier; the host checks the sums.
//
// Build and run (jobs/horizon/h_k3_build.sbatch does both):
//   nvcc -O2 -arch=sm_100 -o k3_shmem_probe k3_shmem_probe.cu
//   ./k3_shmem_probe [BYTES [THREADS [BLOCKS]]]
// Exit status 0 when the kernel ran and every block's sum is right, 1 when
// not, 2 when the device's opt-in limit is below BYTES (no launch).

#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <vector>

#define CHECK(call)                                                          \
   do {                                                                      \
      cudaError_t e_ = (call);                                               \
      if (e_ != cudaSuccess)                                                 \
      {                                                                      \
         std::printf("CUDA error %s at %s:%d: %s\n", #call, __FILE__,        \
                     __LINE__, cudaGetErrorString(e_));                      \
         return 1;                                                           \
      }                                                                      \
   } while (0)

// n doubles of shared memory per block; out[block] = sum of the array
__global__ void ProbeKernel(int n, double *out)
{
   extern __shared__ double s[];
   for (int i = threadIdx.x; i < n; i += blockDim.x) { s[i] = (double) (i + blockIdx.x); }
   __syncthreads();
   if (threadIdx.x == 0)
   {
      double sum = 0.0;
      for (int i = 0; i < n; i++) { sum += s[i]; }
      out[blockIdx.x] = sum;
   }
}

int main(int argc, char **argv)
{
   const int bytes = argc > 1 ? std::atoi(argv[1]) : 51264;
   const int threads = argc > 2 ? std::atoi(argv[2]) : 390;
   const int blocks = argc > 3 ? std::atoi(argv[3]) : 1024;
   if (bytes < 8 || bytes % 8 != 0 || threads < 1 || blocks < 1)
   {
      std::printf("usage: k3_shmem_probe [BYTES (multiple of 8) [THREADS [BLOCKS]]]\n");
      return 1;
   }
   int dev = 0, plain = 0, optin = 0, max_threads = 0;
   CHECK(cudaGetDevice(&dev));
   cudaDeviceProp prop;
   CHECK(cudaGetDeviceProperties(&prop, dev));
   CHECK(cudaDeviceGetAttribute(&plain, cudaDevAttrMaxSharedMemoryPerBlock, dev));
   CHECK(cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
   CHECK(cudaDeviceGetAttribute(&max_threads, cudaDevAttrMaxThreadsPerBlock, dev));
   std::printf("device %d: %s, compute capability %d.%d\n", dev, prop.name, prop.major, prop.minor);
   std::printf("shared memory per block: %d bytes without opt-in, %d bytes with opt-in; "
               "max threads per block %d\n", plain, optin, max_threads);
   std::printf("request: %d bytes of dynamic shared memory, %d threads per block, %d blocks\n",
               bytes, threads, blocks);
   if (optin < bytes || max_threads < threads)
   {
      std::printf("PROBE: NO LAUNCH (the device's limits are below the request)\n");
      return 2;
   }
   CHECK(cudaFuncSetAttribute(ProbeKernel, cudaFuncAttributeMaxDynamicSharedMemorySize, bytes));
   const int n = bytes / 8;
   double *d_out = nullptr;
   CHECK(cudaMalloc(&d_out, blocks * sizeof(double)));
   ProbeKernel<<<blocks, threads, bytes>>>(n, d_out);
   CHECK(cudaGetLastError());
   CHECK(cudaDeviceSynchronize());
   std::vector<double> out(blocks);
   CHECK(cudaMemcpy(out.data(), d_out, blocks * sizeof(double), cudaMemcpyDeviceToHost));
   CHECK(cudaFree(d_out));
   int bad = 0;
   for (int b = 0; b < blocks; b++)
   {
      // sum_{i<n} (i + b) = n (n - 1) / 2 + n b, exact in double here
      const double want = 0.5 * n * (n - 1.0) + (double) n * b;
      if (out[b] != want) { bad++; }
   }
   std::printf("PROBE: %s (%d of %d blocks with a wrong sum)\n", bad == 0 ? "PASS" : "FAIL", bad, blocks);
   return bad == 0 ? 0 : 1;
}
