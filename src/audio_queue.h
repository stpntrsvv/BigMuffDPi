/* Включается только из audio_io.c. DMA публикует входы, PendSV публикует выходы. */
enum { QUEUE_DEPTH = DAC_SAMPLES / HALF_SAMPLES };
_Static_assert(QUEUE_DEPTH == 4U, "Ожидаются четыре блока ЦАП");
static uint16_t snapshots[QUEUE_DEPTH][HALF_SAMPLES];
static volatile uint32_t produced, published, queue_fault, queue_peak;
static uint32_t timer_origin;
static volatile int32_t min_copy_margin = INT32_MAX, min_store_margin = INT32_MAX;
#ifdef MUFF_LONG_TEST
static uint32_t irq_index, first_irq, last_irq;
static volatile uint32_t checked_slots;
volatile uint32_t replay_queue[12];
#endif

/* Между соседними сроками меньше 2^31 тактов. Счётчик DWT может переполняться. */
static inline int32_t time_left(uint32_t boundary)
{
    return (int32_t)(timer_origin + boundary * BLOCK_BUDGET_CYCLES - DWT->CYCCNT);
}

static void queue_stop(uint32_t reason)
{
    queue_fault = reason;
#ifdef MUFF_LONG_TEST
    stop_replay(4);
#else
    TIM6->CR1 &= ~TIM_CR1_CEN;
    NVIC_DisableIRQ(DMA1_Channel1_IRQn);
    /* До перезапуска не повторяем старые блоки. */
    DAC1->CR &= ~(DAC_CR_DMAEN1 | DAC_CR_TEN1);
    DAC1->DHR12R1 = (uint32_t)MID_CODE;
#endif
}

static void process_half(size_t offset);

void PendSV_Handler(void)
{
    /* Повторные запросы PendSV могут объединиться. Счётчики сохраняют все блоки. */
    while (!queue_fault && block_count != produced) {
        __DMB();
        process_half((block_count & 1U) * HALF_SAMPLES);
#ifdef MUFF_LONG_TEST
        if (replay_status != 1U) break;
#endif
    }
    __DSB();
}

static void capture_block(void)
{
    const uint32_t flags = DMA1->ISR;
    const uint32_t events = flags & (DMA_ISR_HTIF1 | DMA_ISR_TCIF1);
    DMA1->IFCR = flags & (DMA_IFCR_CHTIF1 | DMA_IFCR_CTCIF1 | DMA_IFCR_CTEIF1);
    if ((flags & (DMA_ISR_TEIF1 | DMA_ISR_TEIF2)) || (ADC1->ISR & ADC_ISR_OVR) ||
        (DAC1->SR & DAC_SR_DMAUDR1)) {
        ++dma_transfer_errors;
        queue_stop(1U);
        return;
    }
    if (!events) return;
#ifdef MUFF_LONG_TEST
    const uint32_t n = irq_index++;
    const uint32_t edge = DWT->CYCCNT;
    if (!n) first_irq = edge;
    last_irq = edge;
#else
    const uint32_t n = produced;
#endif
    if (events != ((n & 1U) ? DMA_ISR_TCIF1 : DMA_ISR_HTIF1)) {
        ++dma_late_flags;
        queue_stop(2U);
        return;
    }
    /* После преобразования АЦП обе DMA уже прошли границу блока. */
    uint32_t adc_pos = (BUFFER_SAMPLES - DMA1_Channel1->CNDTR) % BUFFER_SAMPLES;
    uint32_t dac_pos = (DAC_SAMPLES - DMA1_Channel2->CNDTR) % DAC_SAMPLES;
    if (adc_pos != ((n+1U)*HALF_SAMPLES) % BUFFER_SAMPLES ||
        dac_pos != ((n+1U)*HALF_SAMPLES) % DAC_SAMPLES) {
        queue_stop(3U);
        return;
    }
#ifdef MUFF_LONG_TEST
    if (n >= QUEUE_DEPTH) ++checked_slots;
    const uint32_t total = limit * (QUEUE_FRAMES / HALF_SAMPLES);
    if (n+1U == total+QUEUE_DEPTH) {
        stop_replay(2U);
        return;
    }
#endif
    /* На этой границе следующий блок ЦАП должен быть опубликован. */
    if ((uint32_t)(n - published) >= QUEUE_DEPTH-1U) {
        queue_stop(4U);
        return;
    }
#ifdef MUFF_LONG_TEST
    if (n >= total) return;
#endif
    const uint32_t depth = n+1U-published;
    if (depth > queue_peak) queue_peak = depth;
    const volatile uint16_t *src = adc_buffer + (n & 1U)*HALF_SAMPLES;
    uint16_t *dst = snapshots[n % QUEUE_DEPTH];
    for (size_t i=0; i<HALF_SAMPLES; ++i) dst[i] = src[i];
    __DMB();
    const int32_t margin = time_left(n+2U);
    if (margin < min_copy_margin) min_copy_margin = margin;
    if (margin <= 0) {
        queue_stop(5U);
        return;
    }
    produced = n+1U;
    SCB->ICSR = SCB_ICSR_PENDSVSET_Msk;
}

void DMA1_Channel1_IRQHandler(void)
{
    capture_block();
    __DSB();
}

static void store_block(uint32_t n)
{
    uint16_t *dst = dac_buffer + (n % QUEUE_DEPTH)*HALF_SAMPLES;
    if (queue_fault) return;
    for (size_t i=0; i<HALF_SAMPLES; ++i) dst[i] = to_dac(output_block[i]);
    __DMB();
    const int32_t margin = time_left(n+QUEUE_DEPTH);
    if (margin < min_store_margin) min_store_margin = margin;
    if (margin <= 0) {
        queue_stop(6U);
        return;
    }
    published = n+1U;
}
