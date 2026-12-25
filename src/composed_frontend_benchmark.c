#if defined(COMPOSED_FRONTEND_BENCHMARK) || defined(COMPOSED_PEDAL_RUNTIME) || defined(COMPOSED_PEDAL_HOST)
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>
#ifndef COMPOSED_PEDAL_HOST
#include "stm32g4xx.h"
#endif
#if defined(COMPOSED_WEACT_MID)
#include "composed_frontend_fixture_weact_mid.h"
#elif defined(COMPOSED_GENERALIZED_ALPHA02)
#include "composed_frontend_fixture_alpha02.h"
#elif defined(COMPOSED_BDF2)
#include "composed_frontend_fixture_bdf2.h"
#else
#include "composed_frontend_fixture.h"
#endif
#include "composed_pedal.h"
#ifdef COMPOSED_FRONTEND_BENCHMARK
#include "port_multirate_fixture.h"
#endif

#define PASSES 8U
#define FS 25.8649e-3F
#define DS (1.9F*25.8649e-3F)
#define IS 10.025e-15F
#define DIS2 4.0e-9F
#if defined(WEACT_G474) && defined(COMPOSED_PEDAL_RUNTIME)
#define DSP_RAM_CODE __attribute__((section(".RamFunc")))
#else
#define DSP_RAM_CODE
#endif
typedef union { float f; uint32_t u; } bits_t;
typedef struct { float as[7], as_old[7], aq[3], bs[2], bs_old[2], base, base_old, output;
#if defined(MUFF_TREND) || defined(MUFF_PORT_TEST)
 float trend;
#endif
 float av[3],ac[3],b_linear_min,b_linear_max,ss[4],sq[2],sv[2],sc[2],last_port,previous_input;
#if defined(COMPOSED_BDF2) || defined(COMPOSED_GENERALIZED_ALPHA02)
 float ss_old[4];
#endif
 uint32_t index,fallbacks,adaptive,slow_adaptive,q2_bracketed,holds,fault; } state_t;
#ifdef COMPOSED_FRONTEND_BENCHMARK
static volatile float sink;
#endif

static float pow2(float x,int32_t d){bits_t b={.f=x};int32_t e=(int32_t)((b.u>>23)&255)+d;if(e<=0)return 0;if(e>=255){b.u=0x7f800000;return b.f;}b.u=(b.u&0x807fffff)|((uint32_t)e<<23);return b.f;}
#ifdef COMPOSED_PEDAL_HOST
static void sinhcosh(float x,float*s,float*c){if(x>80)x=80;if(x< -80)x=-80;*s=sinhf(x);*c=coshf(x);}
#else
static DSP_RAM_CODE void sinhcosh(float x,float*s,float*c){const float il=1.44269504089F,l=.69314718056F,k=1073741824.0F,ik=9.313225746e-10F;if(x>80)x=80;if(x< -80)x=-80;float y=x*il;int32_t e=(int32_t)(y+(y>=0?.5F:-.5F));float r=x-(float)e*l;CORDIC->WDATA=(uint32_t)(int32_t)(r*k);int32_t cq=(int32_t)CORDIC->RDATA,sq=(int32_t)CORDIC->RDATA;float p=pow2((float)(cq+sq)*ik,e),n=pow2((float)(cq-sq)*ik,-e);*s=.5F*(p-n);*c=.5F*(p+n);}
#endif
static void cached_exp(float s,float c,float*i,float*d){float e=s+c;*i=IS*(e-1);*d=IS*e/FS;}
static void cached_exp_sat(float s,float c,float saturation,float*i,float*d){float e=s+c;*i=saturation*(e-1);*d=saturation*e/FS;}
static void cached_diode(float s,float c,float*i,float*d){*i=DIS2*s;*d=DIS2*c/DS;}
static void update_cache(float oldq,float newq,float scale,float*sv,float*cv,uint32_t*fallbacks){float x=(newq-oldq)/scale,ax=__builtin_fabsf(x);if(ax>.5F){sinhcosh(newq/scale,sv,cv);(*fallbacks)++;return;}float x2=x*x,sd=x+x*x2*(1.0F/6.0F),cd=1.0F+.5F*x2;if(ax>.25F){float x4=x2*x2;sd+=x*x4*(1.0F/120.0F);cd+=x4*(1.0F/24.0F);}float os=*sv,oc=*cv;*sv=os*cd+oc*sd;*cv=oc*cd+os*sd;}
static void refresh(state_t*s){sinhcosh(s->aq[0]/FS,&s->av[0],&s->ac[0]);sinhcosh(s->aq[1]/FS,&s->av[1],&s->ac[1]);sinhcosh(s->aq[2]/DS,&s->av[2],&s->ac[2]);sinhcosh(s->sq[0]/FS,&s->sv[0],&s->sc[0]);sinhcosh(s->sq[1]/FS,&s->sv[1],&s->sc[1]);}
static void refresh_one(state_t*s,uint32_t which){switch(which){case 0:sinhcosh(s->aq[0]/FS,&s->av[0],&s->ac[0]);break;case 1:sinhcosh(s->aq[1]/FS,&s->av[1],&s->ac[1]);break;case 2:sinhcosh(s->aq[2]/DS,&s->av[2],&s->ac[2]);break;case 3:sinhcosh(s->sq[0]/FS,&s->sv[0],&s->sc[0]);break;default:sinhcosh(s->sq[1]/FS,&s->sv[1],&s->sc[1]);break;}}
static void solve3(float matrix[3][3], const float residual[3], float delta[3])
{
    const float a = matrix[0][0], b = matrix[0][1], c = matrix[0][2];
    const float d = matrix[1][0], e = matrix[1][1], f = matrix[1][2];
    const float g = matrix[2][0], h = matrix[2][1], i = matrix[2][2];
    const float c0 = e * i - f * h, c1 = f * g - d * i, c2 = d * h - e * g;
    const float inverse_det = 1.0F / (a * c0 + b * c1 + c * c2);

    delta[0] = inverse_det * (c0 * residual[0] + (c * h - b * i) * residual[1]
                                             + (b * f - c * e) * residual[2]);
    delta[1] = inverse_det * (c1 * residual[0] + (a * i - c * g) * residual[1]
                                             + (c * d - a * f) * residual[2]);
    delta[2] = inverse_det * (c2 * residual[0] + (b * g - a * h) * residual[1]
                                             + (a * e - b * d) * residual[2]);
}

static float dot(const float*a,const float*b,uint32_t n){float v=0;for(uint32_t k=0;k<n;k++)v+=a[k]*b[k];return v;}
static void history(const float*state,const float*older,float*out,uint32_t n){
#ifdef COMPOSED_GENERALIZED_ALPHA02
 for(uint32_t k=0;k<n;k++)out[k]=state[k]+(5.0F/21.0F)*older[k];
#elif defined(COMPOSED_BDF2)
 for(uint32_t k=0;k<n;k++)out[k]=(4.0F*state[k]-older[k])*(1.0F/3.0F);
#else
 (void)older;for(uint32_t k=0;k<n;k++)out[k]=state[k];
#endif
}
static void accept_state(float*state,float*history_state,const float*stage,uint32_t n){
#ifdef COMPOSED_GENERALIZED_ALPHA02
 for(uint32_t k=0;k<n;k++){float delta=1.2F*(stage[k]-state[k]);state[k]+=delta;history_state[k]=1.2F*delta-.2F*history_state[k];}
#else
 for(uint32_t k=0;k<n;k++){history_state[k]=state[k];state[k]=stage[k];}
#endif
}
static bool finite_float(float value)
{
    return (((bits_t){.f = value}.u >> 23U) & 255U) != 255U;
}

enum { Q2_SEGMENT_COUNT = sizeof(composed_b_q_polynomials) / sizeof(composed_b_q_polynomials[0]) };

static float q2_polynomial(float t)
{
    uint32_t segment = 0U;
    while (segment + 1U < Q2_SEGMENT_COUNT
           && t >= composed_b_q_breakpoints[segment + 1U]) {
        ++segment;
    }

    const float *coefficients = composed_b_q_polynomials[segment];
    const float z = (t - coefficients[0]) * coefficients[1];
    float y = coefficients[2] + z * (coefficients[3] + z * (coefficients[4]
              + z * (coefficients[5] + z * (coefficients[6] + z * coefficients[7]))));
    if (y < 0.0F) y = 0.0F;
    if (y > t) y = t;
    return DS * y;
}

static DSP_RAM_CODE __attribute__((noinline)) bool q2_bracketed(float magnitude, float *junction)
{
    const float scaled_influence = composed_b_influence[0][0] * DIS2;
    /* Above the polynomial range, log(2*magnitude/K) closely approximates asinh(magnitude/K). */
    float high = DS * (logf(magnitude) + logf(2.0F / scaled_influence) + 0.001F);
    if (!(high < 80.0F * DS)) {
        return false;
    }

    float low = 0.0F;
    float q = high;
    const float tolerance = magnitude * 8.0e-6F;
    for (uint32_t iteration = 0; iteration < 8U; ++iteration) {
        float sv, cv;
        sinhcosh(q / DS, &sv, &cv);
        const float residual = q + scaled_influence * sv - magnitude;
        if (__builtin_fabsf(residual) <= tolerance) {
            *junction = q;
            return true;
        }
        if (residual > 0.0F) {
            high = q;
        } else {
            low = q;
        }

        const float candidate = q - residual / (1.0F + (scaled_influence / DS) * cv);
        q = (candidate > low && candidate < high) ? candidate : 0.5F * (low + high);
    }
    return false;
}

static bool solve_q2(state_t *state, float linear_q, float *current)
{
    const float magnitude = __builtin_fabsf(linear_q);
    const float t = magnitude * (1.0F / DS);
    if (!finite_float(linear_q)) {
        return false;
    }
    if (linear_q < state->b_linear_min) state->b_linear_min = linear_q;
    if (linear_q > state->b_linear_max) state->b_linear_max = linear_q;

    float junction;
    if (t <= composed_b_q_breakpoints[Q2_SEGMENT_COUNT]) {
        junction = q2_polynomial(t);
    } else {
        ++state->adaptive;
        ++state->q2_bracketed;
        if (!q2_bracketed(magnitude, &junction)) {
            return false;
        }
    }
    *current = (linear_q - __builtin_copysignf(junction, linear_q)) / composed_b_influence[0][0];
    return true;
}

static void front_residual(const float q[3], const float linear_q[3], const float current[3],
                           float residual[3])
{
    for (uint32_t row = 0; row < 3U; ++row) {
        residual[row] = q[row] - linear_q[row] + dot(composed_a_influence[row], current, 3U);
    }
}

static DSP_RAM_CODE void front_correction(const float residual[3], const float derivative[3], float delta[3])
{
    float jacobian[3][3];
    for (uint32_t row = 0; row < 3U; ++row) {
        for (uint32_t column = 0; column < 3U; ++column) {
            jacobian[row][column] = (row == column) + composed_a_influence[row][column] * derivative[column];
        }
    }
    solve3(jacobian, residual, delta);
}

static void front_currents(const float sv[3], const float cv[3], float current[3], float derivative[3])
{
    cached_exp(sv[0], cv[0], &current[0], &derivative[0]);
    cached_exp(sv[1], cv[1], &current[1], &derivative[1]);
    cached_diode(sv[2], cv[2], &current[2], &derivative[2]);
}

static void solve2(const float jacobian[2][2], const float residual[2], float delta[2])
{
    const float a = jacobian[0][0], b = jacobian[0][1];
    const float c = jacobian[1][0], d = jacobian[1][1];
    const float inverse_det = 1.0F / (a * d - b * c);
    delta[0] = (d * residual[0] - b * residual[1]) * inverse_det;
    delta[1] = (a * residual[1] - c * residual[0]) * inverse_det;
}

static float exact_residual(uint32_t count, const float influence[count][count],
                            const float linear_q[], const float q[],
                            float sv[], float cv[], float current[], float derivative[], float residual[])
{
    for (uint32_t i = 0; i < count; ++i) {
        if (!finite_float(q[i])) {
            return INFINITY;
        }
        if (i == 2U) {
            sinhcosh(q[i] / DS, &sv[i], &cv[i]);
            cached_diode(sv[i], cv[i], &current[i], &derivative[i]);
        } else {
            const float saturation = (count == 2U && i == 1U) ? 12.0e-15F : IS;
            sinhcosh(q[i] / FS, &sv[i], &cv[i]);
            cached_exp_sat(sv[i], cv[i], saturation, &current[i], &derivative[i]);
        }
    }

    float norm = 0.0F;
    for (uint32_t row = 0; row < count; ++row) {
        residual[row] = q[row] - linear_q[row] + dot(influence[row], current, count);
        if (!finite_float(residual[row])) {
            return INFINITY;
        }
        const float magnitude = __builtin_fabsf(residual[row]);
        if (magnitude > norm) {
            norm = magnitude;
        }
    }
    return norm;
}

static DSP_RAM_CODE __attribute__((noinline)) bool solve_damped(
    uint32_t count, const float influence[count][count], const float linear_q[],
    float q[], float sv[], float cv[], float current[])
{
    float guess[3], candidate[3], derivative[3], residual[3];
    memcpy(guess, q, count * sizeof(float));
    float norm = exact_residual(count, influence, linear_q, guess, sv, cv, current, derivative, residual);

    for (uint32_t iteration = 0; norm > 1.0e-4F && iteration < 16U; ++iteration) {
        if (!finite_float(norm)) {
            return false;
        }

        float delta[3];
        if (count == 3U) {
            front_correction(residual, derivative, delta);
        } else {
            const float jacobian[2][2] = {
                {1.0F + influence[0][0] * derivative[0], influence[0][1] * derivative[1]},
                {influence[1][0] * derivative[0], 1.0F + influence[1][1] * derivative[1]},
            };
            solve2(jacobian, residual, delta);
        }

        float trial_norm;
        float scale = 1.0F;
        for (;;) {
            for (uint32_t i = 0; i < count; ++i) {
                candidate[i] = guess[i] - scale * delta[i];
            }
            trial_norm = exact_residual(count, influence, linear_q, candidate, sv, cv, current, derivative, residual);
            if (trial_norm < norm) {
                break;
            }
            if (scale <= 1.0F / 256.0F) {
                return false;
            }
            scale *= 0.5F;
        }
        memcpy(guess, candidate, count * sizeof(float));
        norm = trial_norm;
    }
    if (norm > 1.0e-4F) {
        return false;
    }
    memcpy(q, guess, count * sizeof(float));
    return true;
}

#ifndef MUFF_FRONT_LIMIT
#define MUFF_FRONT_LIMIT 2.0F
#endif

static bool solve_front(state_t *state, const float linear_q[3], float current[3])
{
    float derivative[3], residual[3], delta[3];
    front_currents(state->av, state->ac, current, derivative);
    front_residual(state->aq, linear_q, current, residual);
    front_correction(residual, derivative, delta);

    if (!(__builtin_fabsf(delta[0]) <= MUFF_FRONT_LIMIT * FS &&
          __builtin_fabsf(delta[1]) <= MUFF_FRONT_LIMIT * FS &&
          __builtin_fabsf(delta[2]) <= MUFF_FRONT_LIMIT * DS)) {
        ++state->adaptive;
        return solve_damped(3U, composed_a_influence, linear_q, state->aq, state->av, state->ac, current);
    }

    const float scales[3] = {FS, FS, DS};
    for (uint32_t i = 0; i < 3U; ++i) {
        const float old = state->aq[i];
        state->aq[i] -= delta[i];
        update_cache(old, state->aq[i], scales[i], &state->av[i], &state->ac[i], &state->fallbacks);
    }
    front_currents(state->av, state->ac, current, derivative);
    return true;
}

static bool slow_stage(state_t *state, float port, const float previous[4])
{
    float linear_q[2], current[2], derivative[2];
    for (uint32_t i = 0; i < 2U; ++i) {
        linear_q[i] = composed_slow_active_bias[i] + composed_slow_active_port[i] * port
                      + dot(composed_slow_active_state[i], previous, 4U);
    }
    for (uint32_t pass = 0; pass < 2U; ++pass) {
        cached_exp_sat(state->sv[0], state->sc[0], IS, &current[0], &derivative[0]);
        cached_exp_sat(state->sv[1], state->sc[1], 12.0e-15F, &current[1], &derivative[1]);
        const float residual[2] = {
            state->sq[0] - linear_q[0] + composed_slow_active_influence[0][0] * current[0]
                                       + composed_slow_active_influence[0][1] * current[1],
            state->sq[1] - linear_q[1] + composed_slow_active_influence[1][0] * current[0]
                                       + composed_slow_active_influence[1][1] * current[1],
        };
        if (__builtin_fabsf(residual[0]) < 1.0e-6F && __builtin_fabsf(residual[1]) < 1.0e-6F) {
            break;
        }

        const float jacobian[2][2] = {
            {1.0F + composed_slow_active_influence[0][0] * derivative[0],
                    composed_slow_active_influence[0][1] * derivative[1]},
            {       composed_slow_active_influence[1][0] * derivative[0],
             1.0F + composed_slow_active_influence[1][1] * derivative[1]},
        };
        float delta[2];
        solve2(jacobian, residual, delta);
        const float old[2] = {state->sq[0], state->sq[1]};
        const float candidate[2] = {old[0] - delta[0], old[1] - delta[1]};
        /* A step far into forward conduction can overflow the next Jacobian. */
        if (!(candidate[0] <= 32.0F * FS && candidate[1] <= 32.0F * FS)
            || !finite_float(candidate[0]) || !finite_float(candidate[1])) {
            ++state->adaptive;
            if (!solve_damped(2U, composed_slow_active_influence, linear_q,
                              state->sq, state->sv, state->sc, current)) {
                return false;
            }
            break;
        }

        const bool large = __builtin_fabsf(delta[0]) > 0.25F * FS ||
                           __builtin_fabsf(delta[1]) > 0.25F * FS;
        if (large) {
            ++state->adaptive;
            ++state->slow_adaptive;
        }
        for (uint32_t i = 0; i < 2U; ++i) {
            state->sq[i] = candidate[i];
#ifdef COMPOSED_SLOW_SPLIT_REFRESH
            const bool refresh_junction = __builtin_fabsf(delta[i]) > 0.25F * FS;
#else
            const bool refresh_junction = large;
#endif
            if (refresh_junction) {
                sinhcosh(candidate[i] / FS, &state->sv[i], &state->sc[i]);
            } else {
                update_cache(old[i], candidate[i], FS, &state->sv[i], &state->sc[i], &state->fallbacks);
            }
        }
    }

    cached_exp_sat(state->sv[0], state->sc[0], IS, &current[0], &derivative[0]);
    cached_exp_sat(state->sv[1], state->sc[1], 12.0e-15F, &current[1], &derivative[1]);
    float output = composed_slow_output_bias[0] + composed_slow_output_port[0] * port
                   + dot(composed_slow_output_state, previous, 4U)
                   - dot(composed_slow_output_active, current, 2U);
#ifdef COMPOSED_GENERALIZED_ALPHA02
    output = state->output + 1.2F * (output - state->output);
#endif
    if (!finite_float(output)) {
        return false;
    }

    float next[4];
    for (uint32_t i = 0; i < 4U; ++i) {
        next[i] = composed_slow_state_bias[i] + composed_slow_state_port[i] * port
                  + dot(composed_slow_state_transition[i], previous, 4U)
                  - dot(composed_slow_state_active[i], current, 2U);
    }
    state->output = output;
#if defined(COMPOSED_BDF2) || defined(COMPOSED_GENERALIZED_ALPHA02)
    accept_state(state->ss, state->ss_old, next, 4U);
#else
    memcpy(state->ss, next, sizeof(next));
#endif
    state->last_port = port;
    return true;
}

static void reset_signal_state(state_t *state)
{
    memcpy(state->as, composed_a_dc_state, sizeof(state->as));
    memcpy(state->aq, composed_a_dc_q, sizeof(state->aq));
    memcpy(state->bs, composed_b_dc_state, sizeof(state->bs));
    memcpy(state->ss, composed_slow_dc_state, sizeof(state->ss));
    memcpy(state->sq, composed_slow_dc_q, sizeof(state->sq));
#ifdef COMPOSED_GENERALIZED_ALPHA02
    memset(state->as_old, 0, sizeof(state->as_old));
    memset(state->bs_old, 0, sizeof(state->bs_old));
    memset(state->ss_old, 0, sizeof(state->ss_old));
#else
    memcpy(state->as_old, composed_a_dc_state, sizeof(state->as_old));
    memcpy(state->bs_old, composed_b_dc_state, sizeof(state->bs_old));
#ifdef COMPOSED_BDF2
    memcpy(state->ss_old, composed_slow_dc_state, sizeof(state->ss_old));
#endif
#endif
    state->base = state->base_old = COMPOSED_Q2_DC_BASE;
#if defined(MUFF_TREND) || defined(MUFF_PORT_TEST)
    state->trend = 0.0F;
#endif
    state->output = state->last_port = state->previous_input = 0.0F;
    state->index = 0U;
    refresh(state);
}

static void reset(state_t *state)
{
    *state = (state_t){0};
    reset_signal_state(state);
}

static __attribute__((noinline)) void recover(state_t *state, uint32_t fault)
{
    reset_signal_state(state);
    state->fault = fault;
    ++state->holds;
}

#ifdef MUFF_PORT_TEST
/* На компьютере можно повторить один шаг с заданным напряжением на R12. */
static float test_boundary;
#endif

static DSP_RAM_CODE __attribute__((noinline)) void step(state_t *state, float input)
{
#ifndef COMPOSED_PEDAL_HOST_FULL_REFRESH
    const uint32_t fallback_before = state->fallbacks;
#endif
    float front_history[7], q2_history[2];
    history(state->as, state->as_old, front_history, 7U);
    history(state->bs, state->bs_old, q2_history, 2U);
#ifdef COMPOSED_GENERALIZED_ALPHA02
    const float stage_input = state->previous_input + (5.0F / 6.0F) * (input - state->previous_input);
    const float predicted = state->base + (5.0F / 6.0F) * (state->base - state->base_old);
#else
    const float stage_input = input;
#if defined(MUFF_PORT_TEST)
    const float predicted = test_boundary;
#elif defined(MUFF_TREND)
    state->trend += 0.5F * ((state->base - state->base_old) - state->trend);
    const float predicted = state->base + state->trend;
#elif defined(MUFF_HOLD)
    const float predicted = state->base;
#else
    const float predicted = 2.0F * state->base - state->base_old;
#endif
#endif

    float front_linear_q[3], front_current[3];
    for (uint32_t i = 0; i < 3U; ++i) {
        front_linear_q[i] = composed_a_q_bias[i] + composed_a_q_input[i] * stage_input
                            + composed_a_q_boundary[i] * predicted
                            + dot(composed_a_q_state[i], front_history, 7U);
    }
    if (!solve_front(state, front_linear_q, front_current)) {
        recover(state, 1U);
        return;
    }
    const float drive = composed_a_drive_bias[0] + composed_a_drive_input[0] * stage_input
                        + composed_a_drive_boundary[0] * predicted
                        + dot(composed_a_drive_state, front_history, 7U)
                        - dot(composed_a_drive_active, front_current, 3U);
    if (!finite_float(drive)) {
        recover(state, 1U);
        return;
    }

    float load_history[4];
#if defined(COMPOSED_BDF2) || defined(COMPOSED_GENERALIZED_ALPHA02)
    history(state->ss, state->ss_old, load_history, 4U);
#else
    history(state->ss, state->ss, load_history, 4U);
#endif
#ifdef MUFF_DYNAMIC_LOAD
    const float offset = composed_port_history[0] + dot(composed_port_history + 1, load_history, 4U);
#else
    const float offset = composed_port[0];
#endif
    const float q2_linear_q = composed_b_q_bias[0] + composed_b_q_input[0] * drive
                              + composed_b_q_port[0] * offset + dot(composed_b_q_state[0], q2_history, 2U);
    float q2_current;
    if (!solve_q2(state, q2_linear_q, &q2_current)) {
        recover(state, 2U);
        return;
    }
    const float base = composed_b_base_bias[0] + composed_b_base_input[0] * drive
                       + composed_b_base_port[0] * offset + dot(composed_b_base_state, q2_history, 2U)
                       - composed_b_base_active[0] * q2_current;
    const float collector = composed_b_collector_bias[0] + composed_b_collector_input[0] * drive
                            + composed_b_collector_port[0] * offset + dot(composed_b_collector_state, q2_history, 2U)
                            - composed_b_collector_active[0] * q2_current;
    if (!finite_float(base) || !finite_float(collector)) {
        recover(state, 2U);
        return;
    }
    if (!slow_stage(state, collector, load_history)) {
        recover(state, 3U);
        return;
    }

    float next_front[7], next_q2[2];
    for (uint32_t i = 0; i < 7U; ++i) {
        next_front[i] = composed_a_state_bias[i] + composed_a_state_input[i] * stage_input
                        + composed_a_state_boundary[i] * predicted
                        + dot(composed_a_state_transition[i], front_history, 7U)
                        - dot(composed_a_state_active[i], front_current, 3U);
    }
    for (uint32_t i = 0; i < 2U; ++i) {
        next_q2[i] = composed_b_state_bias[i] + composed_b_state_input[i] * drive
                     + composed_b_state_port[i] * offset + dot(composed_b_state_transition[i], q2_history, 2U)
                     - composed_b_state_active[i][0] * q2_current;
    }
    accept_state(state->as, state->as_old, next_front, 7U);
    accept_state(state->bs, state->bs_old, next_q2, 2U);
    state->base_old = state->base;
#ifdef COMPOSED_GENERALIZED_ALPHA02
    state->base += 1.2F * (base - state->base);
    state->previous_input = input;
#else
    state->base = base;
#endif

    ++state->index;
#ifdef COMPOSED_PEDAL_HOST_FULL_REFRESH
    if ((state->index & 15U) == 0U) {
        refresh(state);
    }
#else
    if ((state->index & 15U) == 0U && state->fallbacks == fallback_before) {
        refresh_one(state, (state->index >> 4U) % 5U);
    }
#endif
}

#if defined(COMPOSED_PEDAL_RUNTIME) || defined(COMPOSED_PEDAL_HOST)
static state_t runtime_state;

void composed_pedal_init(void)
{
#ifndef COMPOSED_PEDAL_HOST
 RCC->AHB1ENR |= RCC_AHB1ENR_CORDICEN;
 (void)RCC->AHB1ENR;
 RCC->AHB1RSTR |= RCC_AHB1RSTR_CORDICRST;
 RCC->AHB1RSTR &= ~RCC_AHB1RSTR_CORDICRST;
 (void)RCC->AHB1RSTR;
 CORDIC->CSR = CORDIC_CSR_FUNC_2 | CORDIC_CSR_FUNC_0 | CORDIC_CSR_PRECISION_2 |
               CORDIC_CSR_PRECISION_1 | CORDIC_CSR_SCALE_0 | CORDIC_CSR_NRES;
#endif
 reset(&runtime_state);
}

float composed_pedal_process_sample(float input)
{
 step(&runtime_state,input);
 return runtime_state.output;
}

uint32_t composed_pedal_fallback_count(void)
{
 return runtime_state.fallbacks;
}

uint32_t composed_pedal_adaptive_count(void)
{
 return runtime_state.adaptive;
}

uint32_t composed_pedal_fault_stage(void)
{
 return runtime_state.fault;
}

uint32_t composed_pedal_hold_count(void)
{
 return runtime_state.holds;
}

float composed_pedal_last_port(void)
{
 return runtime_state.last_port;
}

float composed_pedal_q2_linear_min(void)
{
 return runtime_state.b_linear_min;
}

float composed_pedal_q2_linear_max(void)
{
 return runtime_state.b_linear_max;
}
#endif

#ifdef COMPOSED_FRONTEND_BENCHMARK
static uint32_t count(void){__asm volatile("":::"memory");uint32_t x=DWT->CYCCNT;__asm volatile("":::"memory");return x;}
static void clockinit(void){RCC->APB1ENR1|=RCC_APB1ENR1_PWREN;PWR->CR5&=~PWR_CR5_R1MODE;PWR->CR1=(PWR->CR1&~PWR_CR1_VOS)|PWR_CR1_VOS_0;while(PWR->SR2&PWR_SR2_VOSF){}FLASH->ACR=FLASH_ACR_PRFTEN|FLASH_ACR_ICEN|FLASH_ACR_DCEN|FLASH_ACR_LATENCY_4WS;RCC->CR|=RCC_CR_HSION;while(!(RCC->CR&RCC_CR_HSIRDY)){}RCC->CR&=~RCC_CR_PLLON;while(RCC->CR&RCC_CR_PLLRDY){}RCC->PLLCFGR=RCC_PLLCFGR_PLLSRC_HSI|(3UL<<RCC_PLLCFGR_PLLM_Pos)|(85UL<<RCC_PLLCFGR_PLLN_Pos)|RCC_PLLCFGR_PLLREN;RCC->CR|=RCC_CR_PLLON;while(!(RCC->CR&RCC_CR_PLLRDY)){}RCC->CFGR=(RCC->CFGR&~(RCC_CFGR_SW|RCC_CFGR_HPRE|RCC_CFGR_PPRE1|RCC_CFGR_PPRE2))|RCC_CFGR_SW_PLL;while((RCC->CFGR&RCC_CFGR_SWS)!=RCC_CFGR_SWS_PLL){}SystemCoreClock=170000000;}
static void uartinit(void){RCC->AHB2ENR|=RCC_AHB2ENR_GPIOAEN;RCC->APB1ENR1|=RCC_APB1ENR1_USART2EN;GPIOA->MODER=(GPIOA->MODER&~(3UL<<4))|(2UL<<4);GPIOA->AFR[0]=(GPIOA->AFR[0]&~(15UL<<8))|(7UL<<8);USART2->BRR=(SystemCoreClock+57600)/115200;USART2->CR1=USART_CR1_TE|USART_CR1_UE;while(!(USART2->ISR&USART_ISR_TEACK)){} }
static void ch(char c){while(!(USART2->ISR&USART_ISR_TXE)){}USART2->TDR=(uint8_t)c;}static void txt(const char*x){while(*x)ch(*x++);}static void num(uint32_t v){char d[10];uint32_t n=0;do{d[n++]=(char)('0'+v%10);v/=10;}while(v);while(n)ch(d[--n]);}static void report(const char*n,uint32_t v){txt(n);ch('=');num(v);txt("\r\n");}
#ifdef COMPOSED_BLOCK_BENCHMARK
extern const uint8_t composed_chord_wav_start[];
extern const uint8_t composed_chord_wav_end[];
static uint32_t le32(const uint8_t*p){return (uint32_t)p[0]|((uint32_t)p[1]<<8)|((uint32_t)p[2]<<16)|((uint32_t)p[3]<<24);}
int main(void){
 clockinit();uartinit();CoreDebug->DEMCR|=CoreDebug_DEMCR_TRCENA_Msk;DWT->CYCCNT=0;DWT->CTRL|=DWT_CTRL_CYCCNTENA_Msk;RCC->AHB1ENR|=RCC_AHB1ENR_CORDICEN;RCC->AHB1RSTR|=RCC_AHB1RSTR_CORDICRST;RCC->AHB1RSTR&=~RCC_AHB1RSTR_CORDICRST;CORDIC->CSR=CORDIC_CSR_FUNC_2|CORDIC_CSR_FUNC_0|CORDIC_CSR_PRECISION_2|CORDIC_CSR_PRECISION_1|CORDIC_CSR_SCALE_0|CORDIC_CSR_NRES;
 const uint32_t bytes=(uint32_t)(composed_chord_wav_end-composed_chord_wav_start);const uint32_t samples=le32(composed_chord_wav_start+40)/2U;const int16_t*pcm=(const int16_t*)(composed_chord_wav_start+44);int64_t sum=0;float peak=1;
 for(uint32_t n=0;n<samples;n++){sum+=pcm[n];}float mean=(float)sum/(float)samples;for(uint32_t n=0;n<samples;n++){float a=__builtin_fabsf((float)pcm[n]-mean);if(a>peak)peak=a;}
 const uint32_t block_samples=32U;state_t s;reset(&s);uint64_t total=0;uint32_t maximum=0,overruns=0,blocks=0,bad=0,max_block_slow=0;const uint32_t budget=(SystemCoreClock/48000U)*block_samples;
 for(uint32_t base=0;base+block_samples<=samples;base+=block_samples){uint32_t slow_before=s.slow_adaptive,a=count();for(uint32_t n=0;n<block_samples;n++){float input=((float)pcm[base+n]-mean)*(.1F/peak);step(&s,input);float code=2048.0F+s.output*(4095.0F/3.3F);if(code<0)code=0;if(code>4095)code=4095;sink=code;}uint32_t elapsed=count()-a,block_slow=s.slow_adaptive-slow_before;total+=elapsed;if(elapsed>maximum)maximum=elapsed;if(elapsed>budget)overruns++;if(block_slow>max_block_slow)max_block_slow=block_slow;if((((bits_t){.f=s.output}.u>>23)&255U)==255U)bad++;blocks++;}
 uint32_t average=(uint32_t)(total/blocks);for(;;){txt("COMPOSED_FULL_CHORD_BLOCK32_REALTIME_V1\r\n");report("wav_bytes",bytes);report("samples",samples);report("block_samples",block_samples);report("blocks",blocks);report("block_budget_cycles",budget);report("average_block_cycles",average);report("maximum_block_cycles",maximum);report("deadline_overruns",overruns);report("nonfinite_blocks",bad);report("fallback_count",s.fallbacks);report("adaptive_count",s.adaptive);report("slow_large_step_count",s.slow_adaptive);report("max_block_slow_large_steps",max_block_slow);report("q2_bracketed_count",s.q2_bracketed);report("hold_count",s.holds);report("fault_stage",s.fault);report("final_output_bits",(bits_t){.f=s.output}.u);txt("END\r\n");for(volatile uint32_t d=0;d<20000000;d++){} }
}
#else
int main(void){clockinit();uartinit();CoreDebug->DEMCR|=CoreDebug_DEMCR_TRCENA_Msk;DWT->CYCCNT=0;DWT->CTRL|=DWT_CTRL_CYCCNTENA_Msk;RCC->AHB1ENR|=RCC_AHB1ENR_CORDICEN;RCC->AHB1RSTR|=RCC_AHB1RSTR_CORDICRST;RCC->AHB1RSTR&=~RCC_AHB1RSTR_CORDICRST;CORDIC->CSR=CORDIC_CSR_FUNC_2|CORDIC_CSR_FUNC_0|CORDIC_CSR_PRECISION_2|CORDIC_CSR_PRECISION_1|CORDIC_CSR_SCALE_0|CORDIC_CSR_NRES;uint64_t total=0;uint32_t maximum=0,bad=0,fallbacks=0,adaptive=0,holds=0;state_t s;for(uint32_t p=0;p<PASSES;p++){reset(&s);for(uint32_t n=1;n<PORT_STREAM_COUNT;n++){uint32_t a=count();step(&s,port_stream_input[n]);uint32_t c=count()-a;total+=c;if(c>maximum)maximum=c;if((((bits_t){.f=s.output}.u>>23)&255U)==255U)bad++;}fallbacks+=s.fallbacks;adaptive+=s.adaptive;holds+=s.holds;}sink=s.output;uint32_t samples=PASSES*(PORT_STREAM_COUNT-1),average=(uint32_t)(total/samples);for(;;){txt("COMPOSED_FULL_1X_ADAPTIVE_V2\r\n");report("core_hz",SystemCoreClock);report("rate_hz",48000);report("budget_cycles",SystemCoreClock/48000);report("average_cycles",average);report("maximum_cycles",maximum);report("nonfinite_count",bad);report("fallback_count",fallbacks);report("adaptive_count",adaptive);report("hold_count",holds);report("final_output_bits",(bits_t){.f=s.output}.u);txt("END\r\n");for(volatile uint32_t d=0;d<20000000;d++){} }}
#endif
#endif
#endif
