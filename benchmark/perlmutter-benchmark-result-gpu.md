========================================================================================
Boris Pusher Benchmark: CPU Serial vs CPU Threads vs GPU Backends
Julia:       1.13.4
Packages:    TestParticle v0.28.0, BorisPushers v0.3.1, KernelAbstractions v0.10.9
CPU Threads: 128
GPU Backend: CUDA v6.5.1
GPU Device:  NVIDIA A100-SXM4-40GB
Timing: median of 3 runs after one warmup; save_everystep = false
========================================================================================

[1] Analytical Uniform Field Tracing (1000 steps)
----------------------------------------------------------------------------------------
Particles | CPU Ser    | CPU Thr    | KA CPU     | GPU (FP64) | GPU (FP32)
----------------------------------------------------------------------------------------
1000      |   10.39 ms |    0.72 ms |    1.24 ms |    1.52 ms |    1.10 ms
10000     |  103.57 ms |    2.80 ms |    2.68 ms |    1.59 ms |    1.26 ms
100000    | 1016.80 ms |  199.31 ms |   22.52 ms |    7.36 ms |    4.72 ms

  Speedup relative to CPU Serial:
Particles | CPU Thr       | KA CPU        | GPU (FP64)    | GPU (FP32)   
--------------------------------------------------------------------------
1000      | 14.46x        | 8.36x         | 6.85x         | 9.43x        
10000     | 37.02x        | 38.69x        | 65.28x        | 82.45x       
100000    | 5.10x         | 45.15x        | 138.15x       | 215.30x      

  Raw output (bulk `u0` matrix, no ODESolution per particle):
Particles | KA CPU        | GPU (FP64)    | GPU (FP32)   
----------------------------------------------------------------------------------------
1000      |       0.51 ms |       0.74 ms |       0.77 ms
10000     |       1.65 ms |       1.01 ms |       0.80 ms
100000    |      15.29 ms |       3.15 ms |       2.30 ms

  Speedup relative to KA CPU, raw output:
Particles | GPU (FP64)    | GPU (FP32)   
------------------------------------------
1000      | 0.69x         | 0.66x        
10000     | 1.63x         | 2.05x        
100000    | 4.85x         | 6.64x        

  Effective throughput at 100000 particles (1000 steps):
    CPU serial     98.3 | CPU threads    501.7 | KA CPU   4440.0 | GPU FP64  13586.2 | GPU FP32  21174.2 M particle-steps/s

[2] 3D Grid Field Interpolation (32³ Grid, 200 steps, Float32)
----------------------------------------------------------------------------------------
Particles | CPU Thr         | KA CPU          | GPU            
----------------------------------------------------------------------------------------
2000      |         1.14 ms |         1.50 ms |         1.56 ms
10000     |         4.53 ms |         2.89 ms |         1.99 ms
50000     |        15.30 ms |        13.28 ms |         3.94 ms

  `CPU Thr` builds one ODESolution per particle, which with grid fields
  costs far more than the pusher itself; `KA CPU` is the fair CPU baseline.

  Speedup relative to CPU Threads:
Particles | KA CPU        | GPU          
------------------------------------------
2000      | 0.76x         | 0.73x        
10000     | 1.57x         | 2.28x        
50000     | 1.15x         | 3.89x        

  Raw output (bulk `u0` matrix, no ODESolution per particle):
Particles | KA CPU          | GPU            
----------------------------------------------------------------------------------------
2000      |         0.70 ms |         1.02 ms
10000     |         2.08 ms |         1.07 ms
50000     |         9.49 ms |         1.42 ms

  Speedup relative to KA CPU, raw output:
Particles | GPU          
--------------------------
2000      | 0.69x        
10000     | 1.93x        
50000     | 6.70x        

[3] GPU-only large-scale throughput (1000 steps)
----------------------------------------------------------------------------------------
Particles | GPU (FP64)    | GPU (FP32)    | FP32 raw      | FP32 M/s     | Raw M/s     
----------------------------------------------------------------------------------------
100000    |       8.13 ms |       4.91 ms |       1.40 ms |      20359.2 |      71520.7
500000    |      46.30 ms |      28.22 ms |       5.90 ms |      17720.5 |      84803.9
1000000   |     283.48 ms |      56.41 ms |      10.46 ms |      17728.4 |      95604.3
5000000   |    1331.64 ms |     766.52 ms |      47.42 ms |       6523.0 |     105450.9

  Speedup relative to GPU (FP64):
Particles | GPU (FP32)    | FP32 raw     
------------------------------------------
100000    | 1.66x         | 5.82x        
500000    | 1.64x         | 7.85x        
1000000   | 5.03x         | 27.10x       
5000000   | 1.74x         | 28.08x       
  `FP32 raw` uses a bulk `u0` matrix and `raw_output = true`, so no
  ODESolution is built. It changes the host bookkeeping only.

[4] GPU kernel isolation, analytical field (1000000 particles, step sweep)
----------------------------------------------------------------------------------------
Steps     | FP64          | FP32          | FP64 raw      | FP32 raw     
----------------------------------------------------------------------------------------
100       |      83.32 ms |      56.66 ms |      13.88 ms |       7.14 ms
1000      |      81.91 ms |      57.39 ms |      20.00 ms |      11.43 ms
10000     |     142.74 ms |      81.04 ms |      65.67 ms |      40.73 ms
50000     |     336.96 ms |     182.30 ms |     274.59 ms |     137.54 ms
200000    |    1122.34 ms |     577.42 ms |    1061.60 ms |     531.51 ms

  Speedup relative to analytical FP64:
Steps     | FP32          | FP32 raw     
------------------------------------------
100       | 1.47x         | 11.68x       
1000      | 1.43x         | 7.17x        
10000     | 1.76x         | 3.50x        
50000     | 1.85x         | 2.45x        
200000    | 1.94x         | 2.11x        

  Fit of t = a + b*steps at 1000000 particles
    case             variant   | host cost a   | kernel per step b | kernel M steps/s
    ----------------------------------------------------------------------------
    analytical FP64  baseline  |      82.05 ms |         0.0052 ms |        192407.6
    analytical FP64  raw       |      13.57 ms |         0.0052 ms |        190877.7
    analytical FP32  baseline  |      54.65 ms |         0.0026 ms |        383086.0
    analytical FP32  raw       |       9.44 ms |         0.0026 ms |        383336.0
    `a` is the host cost (initialization and ODESolution assembly);
    `b` is the pusher kernel alone. A negative `a` means the model
    does not hold and the fit cannot be trusted. `b` must agree
    between variants, since the raw path changes the host side only.

[5] GPU kernel isolation, 32³ grid field (1000000 particles, step sweep)
----------------------------------------------------------------------------------------
Steps     | grid FP32     | grid FP32 raw
----------------------------------------------------------------------------------------
10        |      82.20 ms |       6.75 ms
100       |      83.39 ms |      10.83 ms
1000      |     109.89 ms |      35.45 ms
10000     |     268.67 ms |     197.89 ms

  Fit of t = a + b*steps at 1000000 particles
    case             variant   | host cost a   | kernel per step b | kernel M steps/s
    ----------------------------------------------------------------------------
    grid FP32        baseline  |      84.79 ms |         0.0185 ms |         54198.6
    grid FP32        raw       |      10.52 ms |         0.0188 ms |         53202.3
    `a` is the host cost (initialization and ODESolution assembly);
    `b` is the pusher kernel alone. A negative `a` means the model
    does not hold and the fit cannot be trusted. `b` must agree
    between variants, since the raw path changes the host side only.

  Grid interpolation costs 7.2x the analytical field per step

========================================================================================
Tips:
 - To run on GPUs (e.g. CUDA, AMDGPU, Metal):
     julia --project=benchmark -t auto benchmark/compare_boris_backends.jl CUDA
 - To run with multiple CPU threads:
     julia --project=benchmark -t auto benchmark/compare_boris_backends.jl
 - Sections [1] and [2] report the default API first, then repeat the
   EnsembleKernel paths with a bulk `u0` matrix and `raw_output = true`.
 - Thread, distributed and multi-node scaling live in run_scaling.jl
   (threads | distributed | multinode); plot with plot_scaling.jl.
========================================================================================
