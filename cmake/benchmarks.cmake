firmware(q3_benchmark SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK)
firmware(q3_fixed_benchmark SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_FIXED_SOLVE_BENCHMARK)
firmware(q3_breakdown SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN)
firmware(q3_inline_stream SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM)
firmware(q3_asm_fast SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM FLAGS -ffast-math)
firmware(q3_asm_unsafe SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM FLAGS -funsafe-math-optimizations)
firmware(q3_asm_finite SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM FLAGS -fno-math-errno -fno-trapping-math -ffinite-math-only -fno-signed-zeros)
firmware(q3_gcc12 SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM)
firmware(q3_gcc12_fast SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM FLAGS -ffast-math)
firmware(q3_local_residual SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM Q3_LOCAL_RESIDUAL)
firmware(q3_local_newton SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM Q3_LOCAL_NEWTON)
firmware(q3_reuse_equal_derivative SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM Q3_REUSE_EQUAL_DERIVATIVE)
firmware(q3_local_both SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM Q3_LOCAL_RESIDUAL Q3_LOCAL_NEWTON)
firmware(q3_scalar_benchmark SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM Q3_SCALAR_BENCHMARK)
if(CMAKE_C_COMPILER_VERSION VERSION_LESS 8)
    firmware(q3_gcc7_reference SOURCES src/q3_benchmark.c
         DEFS Q3_BENCHMARK Q3_BREAKDOWN Q3_INLINE_STREAM)
endif()
firmware(full_pedal_benchmark SOURCES src/full_pedal_benchmark.c src/full_pedal_working.c
         DEFS FULL_PEDAL_BENCHMARK FLAGS -ffp-contract=fast -fstack-usage)
firmware(full_pedal_cheap SOURCES src/full_pedal_benchmark.c src/full_pedal_working.c
         DEFS FULL_PEDAL_BENCHMARK FULL_PEDAL_CHEAP_ONLY FLAGS -ffp-contract=fast -fstack-usage)
firmware(full_pedal_robust SOURCES src/full_pedal_benchmark.c src/full_pedal_working.c
         DEFS FULL_PEDAL_BENCHMARK FULL_PEDAL_ROBUST_ONLY FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_benchmark SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_cached SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK PORT_MULTIRATE_CACHED FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_profile SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK PORT_MULTIRATE_CACHED PORT_MULTIRATE_PROFILE FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_generated SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK PORT_MULTIRATE_CACHED PORT_MULTIRATE_GENERATED_LINEAR FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_generated_profile SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK PORT_MULTIRATE_CACHED PORT_MULTIRATE_GENERATED_LINEAR PORT_MULTIRATE_PROFILE FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_q3_cubic SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK PORT_MULTIRATE_CACHED PORT_MULTIRATE_GENERATED_LINEAR PORT_MULTIRATE_Q3_CUBIC FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_3x3_plus_1 SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK PORT_MULTIRATE_CACHED PORT_MULTIRATE_GENERATED_LINEAR PORT_MULTIRATE_3X3_PLUS_1 FLAGS -ffp-contract=fast -fstack-usage)
firmware(port_multirate_adaptive SOURCES src/port_multirate_benchmark.c
         DEFS PORT_MULTIRATE_BENCHMARK PORT_MULTIRATE_CACHED PORT_MULTIRATE_GENERATED_LINEAR PORT_MULTIRATE_ADAPTIVE FLAGS -ffp-contract=fast -fstack-usage)
