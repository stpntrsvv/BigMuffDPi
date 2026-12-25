/* Стенд для передачи длинной записи. Подключается только из audio_io.c. */
#include "board.h"
enum { SLOTS=4, FRAMES=16000, CHUNK_BYTES=FRAMES/8*9, CAPACITY=860 };
_Static_assert(FRAMES % HALF_SAMPLES == 0, "Неполный блок");
volatile uint8_t replay_data[SLOTS][CHUNK_BYTES];
volatile uint32_t replay_seq[SLOTS], replay_status, replay_count;
volatile uint32_t replay_log[CAPACITY][4], replay_summary[32];
static uint32_t crc_table[256], chunk, frame, crc, chunk_max, chunk_sum;
static uint32_t previous_tick, longest_gap, shortest_gap=UINT32_MAX;
static uint64_t gap_sum;
static uint32_t late_half, pending, wrong_order, worst_index, peak_ticks;
#ifndef MUFF_QUEUED
static uint32_t limit;
#else
_Static_assert(FRAMES == (int)QUEUE_FRAMES, "Длина порции не совпала");
#endif
static const volatile uint8_t *packet;

#ifdef MUFF_EARLY_STORE
/* Максимальная длина записи меньше 2^32 периодов выборки.
   Беззнаковое вычитание компенсирует переполнения DWT. */
static uint32_t replay_origin;
static int32_t input_margin=INT32_MAX, output_margin=INT32_MAX;
static uint32_t input_late, output_late, late_blocks, late_in_block;
volatile uint32_t replay_phase[8];

static inline int32_t replay_margin(uint32_t first)
{
    const uint32_t deadline=replay_origin+
        ((block_count+2U)*HALF_SAMPLES+first)*(SystemCoreClock/RATE_HZ);
    return (int32_t)(deadline-DWT->CYCCNT);
}

static inline void replay_check_input(void)
{
    int32_t margin=replay_margin(0);
    if (margin<input_margin) input_margin=margin;
    if (margin<=0) ++input_late;
    late_in_block=0;
}

static inline void replay_check_output(uint32_t first)
{
    int32_t margin=replay_margin(first);
    if (margin<output_margin) {
        output_margin=margin;
        replay_phase[5]=block_count;
        replay_phase[6]=first;
    }
    if (margin<=0) {
        ++output_late;
        late_in_block=1;
    }
    if (first==24) late_blocks+=late_in_block;
}
#endif

static uint32_t update_crc(uint32_t c,const volatile void *data,unsigned n)
{
    const volatile uint8_t *p=data;
    while (n--) c=(c>>8)^crc_table[(c^*p++)&255U];
    return c;
}

static void stop_replay(uint32_t status)
{
    TIM6->CR1 &= ~TIM_CR1_CEN;
    NVIC_DisableIRQ(DMA1_Channel1_IRQn);
    __DMB();
    replay_status=status;
}

static inline bool replay_ready(uint32_t started)
{
    if (replay_status!=1 || chunk>=limit) return false;
    if (frame==0) {
        if (replay_seq[chunk%SLOTS]!=chunk+1) {
            stop_replay(3);
            return false;
        }
        __DMB();
        crc=~0U;
        chunk_max=chunk_sum=0;
        packet=replay_data[chunk%SLOTS];
    }
    if (block_count) {
        uint32_t gap=started-previous_tick;
        gap_sum+=gap;
        if (gap>longest_gap) longest_gap=gap;
        if (gap<shortest_gap) shortest_gap=gap;
    }
    previous_tick=started;
    return true;
}

static inline uint16_t replay_code(unsigned i)
{
    /* Девять значащих битов для кодов 1792..2303. */
    const volatile uint8_t *p=packet+(i>>3)*9;
    return 1792U+p[i&7U]+(((p[8]>>(i&7U))&1U)<<8U);
}

static void replay_finish(uint32_t started,uint32_t elapsed,size_t offset)
{
#ifdef MUFF_QUEUED
    const uint32_t current=((DAC_SAMPLES-DMA1_Channel2->CNDTR)%DAC_SAMPLES)/HALF_SAMPLES;
    if (current==(block_count-1U)%QUEUE_DEPTH) ++late_half;
#else
    const uint32_t remaining=DMA1_Channel2->CNDTR;
    if ((!offset && (!remaining || remaining>HALF_SAMPLES)) ||
        (offset && remaining && remaining<=HALF_SAMPLES)) ++late_half;
#endif
    if (offset!=((block_count-1)&1U)*HALF_SAMPLES) ++wrong_order;
    if (elapsed>peak_ticks) {peak_ticks=elapsed; worst_index=block_count-1;}
    chunk_sum+=elapsed;
    if (elapsed>chunk_max) chunk_max=elapsed;
    crc=update_crc(crc,packet,36);
    packet+=36;
    frame+=HALF_SAMPLES;
    if (frame==FRAMES) {
        replay_log[chunk][0]=~crc;
        replay_log[chunk][1]=chunk_max;
        replay_log[chunk][2]=chunk_sum;
        replay_log[chunk][3]=deadline_overruns;
        __DMB();
        replay_seq[chunk%SLOTS]=0;
        ++chunk;
        frame=0;
    }
    if (DMA1->ISR & (DMA_ISR_HTIF1 | DMA_ISR_TCIF1)) ++pending;
    uint32_t total=DWT->CYCCNT-started;
    if (total>replay_summary[24]) replay_summary[24]=total;
    if (total>BLOCK_BUDGET_CYCLES) ++replay_summary[25];
#ifndef MUFF_QUEUED
    if (chunk==limit) stop_replay(2);
#endif
}

int main(void)
{
    SCB->VTOR=CCMSRAM_BASE;
    __DSB();
    __ISB();
    board_init();
    audio_engine_init();
    if (!audio_io_init()) NVIC_SystemReset();
    for (uint32_t i=0;i<256;++i) {
        uint32_t c=i;
        for (unsigned j=0;j<8;++j) c=(c>>1)^((0U-(c&1U))&0xedb88320U);
        crc_table[i]=c;
    }
    replay_status=0x5555;
    uint32_t origin=board_millis();
    while (replay_status==0x5555)
        if (board_millis()-origin>16000U) NVIC_SystemReset();
    limit=replay_count;
    if (!limit || limit>CAPACITY || replay_status!=1) NVIC_SystemReset();
    origin=board_millis();
    if (!audio_io_start()) NVIC_SystemReset();
    while (replay_status==1) {
        if (board_millis()-origin>limit*350+10000U) NVIC_SystemReset();
        __WFI();
    }
#ifdef MUFF_EARLY_STORE
    replay_phase[0]=(uint32_t)input_margin;
    replay_phase[1]=(uint32_t)output_margin;
    replay_phase[2]=input_late;
    replay_phase[3]=output_late;
    replay_phase[4]=late_blocks;
    replay_phase[7]=~update_crc(~0U,replay_phase,7*4);
#endif
#ifdef MUFF_QUEUED
    replay_queue[0]=produced;
    replay_queue[1]=published;
    replay_queue[2]=checked_slots;
    replay_queue[3]=queue_peak;
    replay_queue[4]=queue_fault;
    replay_queue[5]=(uint32_t)min_copy_margin;
    replay_queue[6]=(uint32_t)min_store_margin;
    replay_queue[7]=irq_index;
    replay_queue[8]=last_irq-first_irq-(irq_index-1U)*BLOCK_BUDGET_CYCLES;
    replay_queue[9]=DAC_SAMPLES;
    replay_queue[10]=QUEUE_DEPTH;
    replay_queue[11]=~update_crc(~0U,replay_queue,44);
#endif
    replay_summary[0]=block_count;
    replay_summary[1]=maximum_block_cycles;
    replay_summary[2]=deadline_overruns;
    replay_summary[3]=dma_late_flags;
    replay_summary[4]=dma_transfer_errors;
    replay_summary[5]=(DMA1->ISR & DMA_ISR_TEIF2)!=0;
    replay_summary[6]=(DAC1->SR & DAC_SR_DMAUDR1)!=0;
    replay_summary[7]=dac_clip_count;
    replay_summary[8]=nonfinite_count;
    replay_summary[9]=composed_pedal_hold_count();
    replay_summary[10]=composed_pedal_fault_stage();
    replay_summary[11]=late_half;
    replay_summary[12]=pending;
    replay_summary[13]=adc_code_min;
    replay_summary[14]=adc_code_max;
    replay_summary[15]=adc_code_count ? (uint32_t)(adc_code_sum/adc_code_count) : 0;
    replay_summary[16]=(ADC1->ISR & ADC_ISR_OVR)!=0;
    replay_summary[17]=TIM6->ARR;
    replay_summary[18]=DAC1->MCR;
    replay_summary[19]=chunk;
    replay_summary[20]=shortest_gap;
    replay_summary[21]=longest_gap;
    replay_summary[22]=(uint32_t)gap_sum;
    replay_summary[23]=(uint32_t)(gap_sum>>32U);
    replay_summary[26]=wrong_order;
    replay_summary[27]=worst_index;
    replay_summary[28]=replay_status;
    replay_summary[29]=composed_pedal_adaptive_count();
    replay_summary[30]=~update_crc(~0U,replay_log,chunk*16);
    replay_summary[31]=~update_crc(~0U,replay_summary,31*4);
    __DMB();
    replay_status=0x7777;
    origin=board_millis();
    while (board_millis()-origin<12000U) __WFI();
    NVIC_SystemReset();
}
