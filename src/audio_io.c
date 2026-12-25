#include "audio_io.h"
#include "audio_engine.h"
#ifdef COMPOSED_PEDAL_RUNTIME
#include "composed_pedal.h"
#endif
#include "stm32g4xx.h"
#include "stm32g4xx_ll_adc.h"
#include "stm32g4xx_ll_dac.h"
#ifndef WEACT_G474
#include "stm32g4xx_ll_opamp.h"
#endif
#include <stddef.h>
#include <stdint.h>

#ifdef WEACT_G474
#define AUDIO_INPUT_CHANNEL LL_ADC_CHANNEL_14  /* PB11 */
#define AUDIO_INPUT_SAMPLE_TIME LL_ADC_SAMPLINGTIME_247CYCLES_5
#else
#define AUDIO_INPUT_CHANNEL LL_ADC_CHANNEL_13  /* PA1 via OPAMP1 */
#define AUDIO_INPUT_SAMPLE_TIME LL_ADC_SAMPLINGTIME_47CYCLES_5
#endif

/* PA4 = DAC1_OUT1 on both boards. */
#define RATE_HZ 48000U
#define BUFFER_SAMPLES 64U
#define HALF_SAMPLES (BUFFER_SAMPLES / 2U)
#ifdef MUFF_QUEUED
#define DAC_SAMPLES (4U * HALF_SAMPLES)
#else
#define DAC_SAMPLES BUFFER_SAMPLES
#endif
#define MID_CODE 2048.0F
#define VOLTS_PER_CODE (3.3F / 4095.0F)
#define CODES_PER_VOLT (4095.0F / 3.3F)
#define BLOCK_BUDGET_CYCLES ((SystemCoreClock / RATE_HZ) * HALF_SAMPLES)

#if defined(WEACT_G474) && defined(COMPOSED_PEDAL_RUNTIME) && !defined(COMPOSED_RUNTIME_ZERO_INPUT)
#define WEACT_INPUT_COMB
#endif

typedef union { float f; uint32_t u; } float_bits_t;

static uint16_t adc_buffer[BUFFER_SAMPLES];
static uint16_t dac_buffer[DAC_SAMPLES];
static float input_block[HALF_SAMPLES];
static float output_block[HALF_SAMPLES];
static bool initialized;
static volatile uint32_t block_count;
static volatile uint32_t maximum_block_cycles;
static volatile uint32_t deadline_overruns;
static volatile uint32_t dma_late_flags;
static volatile uint32_t dma_transfer_errors;
static volatile uint32_t dac_clip_count;
static volatile uint32_t nonfinite_count;
static volatile uint64_t total_block_cycles;
static volatile uint64_t adc_code_sum;
static volatile uint32_t adc_code_count;
static volatile uint16_t adc_code_min = 4095U;
static volatile uint16_t adc_code_max;
static uint32_t reported_blocks;
#ifdef WEACT_INPUT_COMB
static const float input_comb_update = 1.0F / 32.0F;
static float input_phase_average[HALF_SAMPLES];
static bool input_phase_average_ready;
#endif

static void uart_init(void)
{
    RCC->APB1ENR1 |= RCC_APB1ENR1_USART2EN;
    GPIOA->MODER = (GPIOA->MODER & ~(3UL << 4U)) | (2UL << 4U);
    GPIOA->AFR[0] = (GPIOA->AFR[0] & ~(15UL << 8U)) | (7UL << 8U);
    USART2->BRR = (SystemCoreClock + 57600U) / 115200U;
    USART2->CR1 = USART_CR1_TE | USART_CR1_UE;
    while ((USART2->ISR & USART_ISR_TEACK) == 0U) {}
}

static void uart_char(char value)
{
    while ((USART2->ISR & USART_ISR_TXE) == 0U) {}
    USART2->TDR = (uint8_t)value;
}

static void uart_text(const char *text)
{
    while (*text != '\0') uart_char(*text++);
}

static void uart_u32(uint32_t value)
{
    char digits[10];
    uint32_t count = 0U;
    do { digits[count++] = (char)('0' + value % 10U); value /= 10U; } while (value != 0U);
    while (count != 0U) uart_char(digits[--count]);
}

static void uart_report(const char *name, uint32_t value)
{
    uart_text(name); uart_char('='); uart_u32(value); uart_text("\r\n");
}

static uint16_t to_dac(float sample)
{
    if ((((float_bits_t){.f = sample}.u >> 23U) & 255U) == 255U) {
        ++nonfinite_count;
        sample = 0.0F;
    }
    float code = MID_CODE + sample * CODES_PER_VOLT;
    if (code < 0.0F) { code = 0.0F; ++dac_clip_count; }
    if (code > 4095.0F) { code = 4095.0F; ++dac_clip_count; }
    return (uint16_t)(code + 0.5F);
}

#ifdef MUFF_QUEUED
#ifdef MUFF_LONG_TEST
static void stop_replay(uint32_t status);
static uint32_t limit;
enum { QUEUE_FRAMES = 16000 };
extern volatile uint32_t replay_status;
#endif
#include "audio_queue.h"
#endif
#ifdef MUFF_LONG_TEST
#include "muff_long.h"
#elif defined(MUFF_STREAM_TEST)
enum { TEST_LENGTH=12000, TEST_BLOCKS=6000 };
uint16_t test_input[TEST_LENGTH];
volatile uint32_t test_ticks[TEST_BLOCKS], test_periods[TEST_BLOCKS], test_summary[24];
volatile uint32_t test_mode, test_done;
static uint32_t test_cursor, test_conflicts, test_pending, last_start;
#endif

static void process_half(size_t offset)
{
    const uint32_t started = DWT->CYCCNT;
#ifdef MUFF_LONG_TEST
    if (!replay_ready(started)) return;
#endif
#ifdef WEACT_INPUT_COMB
    if (!input_phase_average_ready) {
#if defined(MUFF_QUEUED) && !defined(MUFF_LONG_TEST)
        const float first_code = (float)snapshots[block_count % QUEUE_DEPTH][0];
#elif defined(MUFF_LONG_TEST)
        const float first_code = (float)replay_code(0);
#else
        const float first_code = (float)adc_buffer[offset];
#endif
        for (size_t i = 0U; i < HALF_SAMPLES; ++i) {
            input_phase_average[i] = first_code;
        }
        input_phase_average_ready = true;
    }
#endif
    for (size_t i = 0U; i < HALF_SAMPLES; ++i) {
#ifdef MUFF_LONG_TEST
#ifdef MUFF_QUEUED
        (void)((volatile uint16_t *)snapshots[block_count % QUEUE_DEPTH])[i];
#else
        (void)((volatile uint16_t *)adc_buffer)[offset+i];
#endif
        const uint16_t adc_code = replay_code(i);
#elif defined(MUFF_QUEUED)
        (void)offset;
        const uint16_t adc_code = snapshots[block_count % QUEUE_DEPTH][i];
#elif defined(MUFF_STREAM_TEST)
        const uint16_t physical = ((volatile uint16_t *)adc_buffer)[offset+i];
        const uint16_t adc_code = test_mode ? test_input[test_cursor+i] : physical;
#else
        const uint16_t adc_code = adc_buffer[offset + i];
#endif
        adc_code_sum += adc_code;
        ++adc_code_count;
        if (adc_code < adc_code_min) adc_code_min = adc_code;
        if (adc_code > adc_code_max) adc_code_max = adc_code;
#ifdef COMPOSED_RUNTIME_ZERO_INPUT
        input_block[i] = 0.0F;
#elif defined(WEACT_INPUT_COMB)
        /* Reject the ADC interference that repeats at each DMA half-buffer. */
        const float residual = (float)adc_code - input_phase_average[i];
        input_phase_average[i] += residual * input_comb_update;
        input_block[i] = residual * (VOLTS_PER_CODE * (1.0F - 0.5F * input_comb_update));
#else
        input_block[i] = ((float)adc_code - MID_CODE) * VOLTS_PER_CODE;
#endif
    }
#ifdef MUFF_QUEUED
    audio_engine_process(input_block, output_block, HALF_SAMPLES);
    store_block(block_count);
#elif defined(MUFF_EARLY_STORE)
    /* Срок читаем по фазе TIM6, учитывая накопленное отставание.
       Предыдущая половина буфера ЦАП к этому времени уже прочитана. */
    replay_check_input();
    for (uint32_t first=0; first<HALF_SAMPLES; first+=8) {
        audio_engine_process(input_block+first, output_block+first, 8);
        for (unsigned j=first;j<first+8;++j)
            dac_buffer[offset+j]=to_dac(output_block[j]);
        __DMB();
        replay_check_output(first);
    }
#else
    audio_engine_process(input_block, output_block, HALF_SAMPLES);
    for (size_t i = 0U; i < HALF_SAMPLES; ++i)
        dac_buffer[offset + i] = to_dac(output_block[i]);
#endif
    const uint32_t elapsed = DWT->CYCCNT - started;
    total_block_cycles += elapsed;
    ++block_count;
    if (elapsed > maximum_block_cycles) maximum_block_cycles = elapsed;
    if (elapsed > BLOCK_BUDGET_CYCLES) ++deadline_overruns;
#ifdef MUFF_LONG_TEST
    replay_finish(started, elapsed, offset);
#elif defined(MUFF_STREAM_TEST)
    const uint32_t remain=DMA1_Channel2->CNDTR;
    if ((offset==0 && (remain==0 || remain>HALF_SAMPLES)) ||
        (offset!=0 && remain!=0 && remain<=HALF_SAMPLES)) ++test_conflicts;
    if (DMA1->ISR & (DMA_ISR_HTIF1 | DMA_ISR_TCIF1)) ++test_pending;
    test_cursor+=HALF_SAMPLES;
    if (test_cursor==TEST_LENGTH) test_cursor=0;
    const uint32_t block=block_count-1U;
    if (block<TEST_BLOCKS) {
        test_periods[block]=block ? started-last_start : 0;
        last_start=started;
        test_ticks[block]=elapsed;
    }
    if (block_count==TEST_BLOCKS) {
        TIM6->CR1 &= ~TIM_CR1_CEN;
        NVIC_DisableIRQ(DMA1_Channel1_IRQn);
        test_done=1;
    }
#endif
}

#ifndef MUFF_QUEUED
void DMA1_Channel1_IRQHandler(void)
{
    const uint32_t status = DMA1->ISR;
    if ((status & (DMA_ISR_HTIF1 | DMA_ISR_TCIF1)) == (DMA_ISR_HTIF1 | DMA_ISR_TCIF1))
        ++dma_late_flags;
    if ((status & DMA_ISR_HTIF1) != 0U) {
        DMA1->IFCR = DMA_IFCR_CHTIF1;
        process_half(0U);
    }
    if ((status & DMA_ISR_TCIF1) != 0U) {
        DMA1->IFCR = DMA_IFCR_CTCIF1;
        process_half(HALF_SAMPLES);
    }
    if ((status & DMA_ISR_TEIF1) != 0U) { DMA1->IFCR = DMA_IFCR_CTEIF1; ++dma_transfer_errors; }
    __DSB();
}

#endif

bool audio_io_init(void)
{
#ifdef WEACT_INPUT_COMB
    input_phase_average_ready = false;
#endif
    RCC->AHB2ENR |= RCC_AHB2ENR_GPIOAEN | RCC_AHB2ENR_ADC12EN | RCC_AHB2ENR_DAC1EN;
    RCC->AHB1ENR |= RCC_AHB1ENR_DMA1EN | RCC_AHB1ENR_DMAMUX1EN;
    RCC->APB1ENR1 |= RCC_APB1ENR1_TIM6EN;
    GPIOA->MODER |= 3UL << (4U * 2U);
    GPIOA->PUPDR &= ~(3UL << (4U * 2U));
#ifdef WEACT_G474
    RCC->AHB2ENR |= RCC_AHB2ENR_GPIOBEN;
    (void)RCC->AHB2ENR;
    GPIOB->MODER |= 3UL << (11U * 2U);
    GPIOB->PUPDR &= ~(3UL << (11U * 2U));
#else
    RCC->APB2ENR |= RCC_APB2ENR_SYSCFGEN;
    (void)RCC->APB2ENR;
    GPIOA->MODER |= 3UL << (1U * 2U);
    GPIOA->PUPDR &= ~(3UL << (1U * 2U));
#endif
    uart_init();
    CoreDebug->DEMCR |= CoreDebug_DEMCR_TRCENA_Msk;
    DWT->CYCCNT = 0U;
    DWT->CTRL |= DWT_CTRL_CYCCNTENA_Msk;
    for (size_t i = 0U; i < BUFFER_SAMPLES; ++i) {
        adc_buffer[i] = (uint16_t)MID_CODE;
#ifdef MUFF_QUEUED
    }
    for (size_t i = 0U; i < DAC_SAMPLES; ++i) {
#endif
        dac_buffer[i] = (uint16_t)MID_CODE;
    }

    ADC12_COMMON->CCR = (ADC12_COMMON->CCR & ~ADC_CCR_CKMODE) |
                        LL_ADC_CLOCK_SYNC_PCLK_DIV4;
#ifndef WEACT_G474
    OPAMP1->CSR = LL_OPAMP_MODE_FOLLOWER | LL_OPAMP_INPUT_NONINVERT_IO0 |
                  LL_OPAMP_INTERNAL_OUPUT_ENABLED | OPAMP_CSR_HIGHSPEEDEN |
                  OPAMP_CSR_OPAMPxEN;
    for (volatile uint32_t i = 0U; i < SystemCoreClock / 100000U; ++i) __NOP();
#endif
    ADC1->CR &= ~ADC_CR_DEEPPWD;
    ADC1->CR |= ADC_CR_ADVREGEN;
    for (volatile uint32_t i = 0U; i < SystemCoreClock / 50000U; ++i) __NOP();
    ADC1->CR |= ADC_CR_ADCAL;
    while ((ADC1->CR & ADC_CR_ADCAL) != 0U) {}
    LL_ADC_SetChannelSamplingTime(ADC1, AUDIO_INPUT_CHANNEL, AUDIO_INPUT_SAMPLE_TIME);
    LL_ADC_REG_SetSequencerRanks(ADC1, LL_ADC_REG_RANK_1, AUDIO_INPUT_CHANNEL);
    ADC1->CFGR = ADC_CFGR_DMAEN | ADC_CFGR_DMACFG |
                 (LL_ADC_REG_TRIG_EXT_TIM6_TRGO & (ADC_CFGR_EXTSEL | ADC_CFGR_EXTEN));
    ADC1->ISR = ADC_ISR_ADRDY;
    ADC1->CR |= ADC_CR_ADEN;
    while ((ADC1->ISR & ADC_ISR_ADRDY) == 0U) {}

    DMA1_Channel1->CPAR = (uint32_t)(uintptr_t)&ADC1->DR;
    DMA1_Channel1->CMAR = (uint32_t)(uintptr_t)adc_buffer;
    DMA1_Channel1->CNDTR = BUFFER_SAMPLES;
    DMA1_Channel1->CCR = DMA_CCR_MINC | DMA_CCR_CIRC | DMA_CCR_HTIE | DMA_CCR_TCIE |
                         DMA_CCR_TEIE | DMA_CCR_PL_1 | DMA_CCR_MSIZE_0 | DMA_CCR_PSIZE_0;
    DMAMUX1_Channel0->CCR = 5U;
    DMA1_Channel2->CPAR = (uint32_t)(uintptr_t)&DAC1->DHR12R1;
    DMA1_Channel2->CMAR = (uint32_t)(uintptr_t)dac_buffer;
    DMA1_Channel2->CNDTR = DAC_SAMPLES;
    /* DHR12R1 requires a word write. DMA zero-extends each 16-bit sample. */
    DMA1_Channel2->CCR = DMA_CCR_MINC | DMA_CCR_CIRC | DMA_CCR_DIR | DMA_CCR_PL_1 |
                         DMA_CCR_MSIZE_0 | DMA_CCR_PSIZE_1;
    DMAMUX1_Channel1->CCR = 6U;

    TIM6->PSC = 0U;
    TIM6->ARR = SystemCoreClock / RATE_HZ - 1U;
    TIM6->CR2 = TIM_CR2_MMS_1;
    TIM6->EGR = TIM_EGR_UG;
    /* Load the timer prescaler before the DAC can see an update trigger. */
#if defined(MUFF_STREAM_TEST) || defined(MUFF_LONG_TEST) || defined(MUFF_RAM_BOOT)
    /* В режиме проверки отсчёты идут на внутренний ЦАП без выхода на PA4. */
    DAC1->MCR=(DAC1->MCR & ~DAC_MCR_MODE1) |
              LL_DAC_OUTPUT_CONNECT_INTERNAL | LL_DAC_OUTPUT_BUFFER_DISABLE;
#else
    DAC1->MCR &= ~DAC_MCR_MODE1;
#endif
    DAC1->DHR12R1 = (uint32_t)MID_CODE;
    DAC1->CR = LL_DAC_TRIG_EXT_TIM6_TRGO | DAC_CR_TEN1 | DAC_CR_DMAEN1 | DAC_CR_EN1;
#ifdef MUFF_QUEUED
    NVIC_SetPriority(PendSV_IRQn, 3U);
#endif
    NVIC_SetPriority(DMA1_Channel1_IRQn, 1U);
    NVIC_EnableIRQ(DMA1_Channel1_IRQn);
    initialized = true;
    return true;
}

bool audio_io_start(void)
{
    if (!initialized) return false;
    DMA1->IFCR = DMA_IFCR_CGIF1 | DMA_IFCR_CGIF2;
    DMA1_Channel2->CCR |= DMA_CCR_EN;
    DMA1_Channel1->CCR |= DMA_CCR_EN;
    ADC1->CR |= ADC_CR_ADSTART;
#ifdef MUFF_QUEUED
    timer_origin = DWT->CYCCNT;
#elif defined(MUFF_EARLY_STORE)
    replay_origin=DWT->CYCCNT;
#endif
    TIM6->CR1 |= TIM_CR1_CEN;
    return true;
}

void audio_io_poll(void)
{
#ifdef MUFF_QUEUED
    static bool fault_reported;
    if (queue_fault && !fault_reported) {
        fault_reported = true;
        uart_report("queue_fault", queue_fault);
    }
#endif
    if ((uint32_t)(block_count - reported_blocks) < 3000U) return;
    __disable_irq();
    const uint32_t blocks = block_count;
    const uint32_t maximum = maximum_block_cycles;
    const uint32_t overruns = deadline_overruns;
    const uint32_t late = dma_late_flags;
    const uint32_t errors = dma_transfer_errors;
    const uint32_t clips = dac_clip_count;
    const uint32_t nonfinite = nonfinite_count;
    const uint64_t total = total_block_cycles;
    const uint64_t adc_sum = adc_code_sum;
    const uint32_t adc_count = adc_code_count;
    const uint32_t adc_min = adc_code_min;
    const uint32_t adc_max = adc_code_max;
    __enable_irq();
    reported_blocks = blocks;
    uart_text("COMPOSED_AUDIO_RUNTIME_V1\r\n");
    uart_report("blocks", blocks);
    uart_report("block_samples", HALF_SAMPLES);
    uart_report("block_budget_cycles", BLOCK_BUDGET_CYCLES);
    uart_report("average_block_cycles", blocks != 0U ? (uint32_t)(total / blocks) : 0U);
    uart_report("maximum_block_cycles", maximum);
    uart_report("deadline_overruns", overruns);
#ifdef MUFF_QUEUED
    uart_report("dac_samples", DAC_SAMPLES);
    uart_report("queue_peak", queue_peak);
    uart_report("queue_fault", queue_fault);
    uart_report("copy_spare_cycles", min_copy_margin > 0 ? (uint32_t)min_copy_margin : 0U);
    uart_report("store_spare_cycles", min_store_margin > 0 ? (uint32_t)min_store_margin : 0U);
#endif
    uart_report("dma_late_flags", late);
    uart_report("dma_transfer_errors", errors);
    uart_report("dac_dma_transfer_error", (DMA1->ISR & DMA_ISR_TEIF2) != 0U);
    uart_report("dac_dma_underrun", (DAC1->SR & DAC_SR_DMAUDR1) != 0U);
    uart_report("dac_clip_count", clips);
    uart_report("nonfinite_count", nonfinite);
    uart_report("adc_code_min", adc_min);
    uart_report("adc_code_max", adc_max);
    uart_report("adc_code_average", adc_count != 0U ? (uint32_t)(adc_sum / adc_count) : 0U);
#ifdef COMPOSED_PEDAL_RUNTIME
    uart_report("dsp_fault_stage", composed_pedal_fault_stage());
    uart_report("dsp_hold_count", composed_pedal_hold_count());
#endif
    uart_text("END\r\n");
}

#ifdef MUFF_STREAM_TEST
#include "board.h"

static uint32_t test_crc(const volatile void *ptr, unsigned size)
{
    const volatile uint8_t *p=ptr;
    uint32_t crc=~0U;
    while (size--) {
        crc^=*p++;
        for (unsigned j=0;j<8;++j) crc=(crc>>1)^((0U-(crc&1U))&0xedb88320U);
    }
    return ~crc;
}

int main(void)
{
    SCB->VTOR=CCMSRAM_BASE;
    __DSB();
    __ISB();
    board_init();
    audio_engine_init();
    if (!audio_io_init()) NVIC_SystemReset();
    test_done=0x5555;
    uint32_t start=board_millis();
    while (test_done==0x5555)
        if (board_millis()-start>12000) NVIC_SystemReset();
    if (test_done!=0 || test_mode>1 || !audio_io_start()) NVIC_SystemReset();
    start=board_millis();
    while (!test_done) {
        if (board_millis()-start>8000) NVIC_SystemReset();
        __WFI();
    }
    test_summary[0]=block_count;
    test_summary[1]=maximum_block_cycles;
    test_summary[2]=deadline_overruns;
    test_summary[3]=dma_late_flags;
    test_summary[4]=dma_transfer_errors;
    test_summary[5]=(DMA1->ISR & DMA_ISR_TEIF2)!=0U;
    test_summary[6]=(DAC1->SR & DAC_SR_DMAUDR1)!=0U;
    test_summary[7]=dac_clip_count;
    test_summary[8]=nonfinite_count;
    test_summary[9]=composed_pedal_hold_count();
    test_summary[10]=composed_pedal_fault_stage();
    test_summary[11]=test_conflicts;
    test_summary[12]=test_pending;
    test_summary[13]=adc_code_min;
    test_summary[14]=adc_code_max;
    test_summary[15]=(uint32_t)(adc_code_sum/adc_code_count);
    test_summary[16]=(ADC1->ISR & ADC_ISR_OVR)!=0U;
    test_summary[17]=TIM6->ARR;
    test_summary[18]=DAC1->MCR;
    test_summary[19]=test_mode;
    test_summary[20]=test_crc(test_input,sizeof test_input);
    test_summary[21]=test_crc(test_ticks,sizeof test_ticks);
    test_summary[22]=test_crc(test_periods,sizeof test_periods);
    test_summary[23]=test_crc(test_summary,23*4);
    __DMB();
    test_done=2;
    start=board_millis();
    while (board_millis()-start<12000) __WFI();
    NVIC_SystemReset();
}
#endif
