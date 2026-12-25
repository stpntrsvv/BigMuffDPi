/* Счётчики переходов в дорогие ветви на входе, совпадающем с кодами платы. */
#include "composed_frontend_benchmark.c"
void simulate(const uint16_t *codes, unsigned n, uint32_t *counters, float *y)
{
    composed_pedal_init();
    float avg[32];
    for (int i=0;i<32;++i) avg[i]=codes[0];
    for (unsigned i=0;i<n;++i) {
        float x=(float)codes[i]-avg[i&31];
        avg[i&31]+=x/32.f;
        y[i]=composed_pedal_process_sample(x*((3.3f/4095.f)*(1.f-0.5f/32.f)));
        if (i%32==31) {
            counters[0]=runtime_state.adaptive;
            counters[1]=runtime_state.slow_adaptive;
            counters[2]=runtime_state.q2_bracketed;
            counters[3]=runtime_state.fallbacks;
            counters[4]=runtime_state.holds;
            counters+=5;
        }
    }
}
