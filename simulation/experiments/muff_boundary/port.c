/* Этот стенд использует внутренние состояния ядра, включая историю BDF2. */
#include "composed_frontend_benchmark.c"

void run(const float *x, float *y, uint32_t n, unsigned *stats, float *peak)
{
    composed_pedal_init();
    for (unsigned i = 0; i < n; i++) {
#ifdef MUFF_PORT_TEST
        /* Изменяется только граничное условие. Время продвигается один раз. */
        const state_t start = runtime_state;
        test_boundary = 2.0F * start.base - start.base_old;
        float err = INFINITY;
        for (unsigned k = 0; k < 32; ++k) {
            runtime_state = start;
            step(&runtime_state, x[i]);
            ++stats[0];
            if (runtime_state.holds != start.holds) {
                ++stats[1];
                break;
            }
            err = fabsf(runtime_state.base - test_boundary);
            if (err <= 1.e-6F) break;
            test_boundary = runtime_state.base;
        }
        if (err > *peak) *peak = err;
        if (err > 1.e-6F) ++stats[2];
        y[i] = runtime_state.output;
#else
        (void)peak;
        y[i] = composed_pedal_process_sample(x[i]);
#endif
    }
    stats[3] = runtime_state.holds;
    stats[4] = runtime_state.adaptive;
}
