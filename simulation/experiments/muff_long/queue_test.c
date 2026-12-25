/* Регрессия порядка DMA. Проверяет код прерываний на ПК без STM32. */
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { BUFFER_SAMPLES=64, HALF_SAMPLES=32, DAC_SAMPLES=128, MID_CODE=2048,
       BLOCK_BUDGET_CYCLES=113312 };
enum { DMA_ISR_HTIF1=4, DMA_ISR_TCIF1=2, DMA_ISR_TEIF1=8, DMA_ISR_TEIF2=128,
       DMA_IFCR_CHTIF1=4, DMA_IFCR_CTCIF1=2, DMA_IFCR_CTEIF1=8,
       ADC_ISR_OVR=16, DAC_SR_DMAUDR1=32, SCB_ICSR_PENDSVSET_Msk=1,
       TIM_CR1_CEN=1, DAC_CR_DMAEN1=2, DAC_CR_TEN1=4, DMA1_Channel1_IRQn=1 };
static struct {
    uint32_t CYCCNT, ISR, IFCR, CNDTR, SR, CR1, CR, DHR12R1, ICSR;
} regs[8], *const DMA1=&regs[0], *const ADC1=&regs[1], *const DAC1=&regs[2],
  *const DMA1_Channel1=&regs[3], *const DMA1_Channel2=&regs[4],
  *const DWT=&regs[5], *const TIM6=&regs[6], *const SCB=&regs[7];
static uint16_t adc_buffer[BUFFER_SAMPLES], dac_buffer[DAC_SAMPLES];
static float output_block[HALF_SAMPLES];
static uint32_t dma_transfer_errors, dma_late_flags, block_count;
static uint16_t to_dac(float x) { return (uint16_t)x; }
static void NVIC_DisableIRQ(unsigned n) { assert(n==1); }
static void __DMB(void) {}
static void __DSB(void) {}
#include "../../../src/audio_queue.h"

static uint16_t sample(uint32_t n, unsigned j)
{
    return (uint16_t)((n*HALF_SAMPLES+j) % 4096U);
}

static void setup(uint32_t first)
{
    memset(regs, 0, sizeof regs);
    memset(dac_buffer, 0, sizeof dac_buffer);
    produced=published=block_count=first;
    queue_fault=queue_peak=dma_transfer_errors=dma_late_flags=0;
    min_copy_margin=min_store_margin=INT32_MAX;
    timer_origin=UINT32_MAX-12345U;
    TIM6->CR1=TIM_CR1_CEN;
}

static void edge(void)
{
    uint32_t n=produced;
    DMA1->ISR=(n & 1U) ? DMA_ISR_TCIF1 : DMA_ISR_HTIF1;
    DMA1_Channel1->CNDTR=BUFFER_SAMPLES-(n+1U)*HALF_SAMPLES%BUFFER_SAMPLES;
    DMA1_Channel2->CNDTR=DAC_SAMPLES-(n+1U)*HALF_SAMPLES%DAC_SAMPLES;
    DWT->CYCCNT=timer_origin+(n+1U)*BLOCK_BUDGET_CYCLES+1200U;
    for (unsigned j=0; j<HALF_SAMPLES; ++j)
        adc_buffer[(n & 1U)*HALF_SAMPLES+j]=sample(n,j);
}

static int preempt;
static void process_half(size_t offset)
{
    uint32_t n=block_count;
    assert(offset==(n & 1U)*HALF_SAMPLES);
    if (preempt) {
        preempt=0;
        edge();
        DMA1_Channel1_IRQHandler();
    }
    for (unsigned j=0; j<HALF_SAMPLES; ++j) {
        uint16_t x=snapshots[n % QUEUE_DEPTH][j];
        assert(x==sample(n,j));
        output_block[j]=(float)x;
    }
    store_block(n);
    ++block_count;
}

static void sequence(uint32_t first)
{
    setup(first);
    for (unsigned step=0; step<160000; ++step) {
        if (step>=QUEUE_DEPTH)
            for (unsigned j=0; j<HALF_SAMPLES; ++j)
                assert(dac_buffer[(produced % QUEUE_DEPTH)*HALF_SAMPLES+j]==sample(produced-QUEUE_DEPTH,j));
        edge();
        DMA1_Channel1_IRQHandler();
        assert(!queue_fault);
        if (step%3==2 || step==159999) PendSV_Handler();
    }
    assert(queue_peak==3 && published==first+160000U && produced==published);
    assert(min_store_margin==BLOCK_BUDGET_CYCLES-1200 && !queue_fault);
}

int main(void)
{
    sequence(0);
    sequence(UINT32_MAX-50U);
    setup(0);
    edge(); DMA1_Channel1_IRQHandler();
    preempt=1; PendSV_Handler();
    assert(published==2 && !queue_fault);

    setup(0); edge(); DMA1->ISR|=DMA_ISR_TEIF1;
    DMA1_Channel1_IRQHandler(); assert(queue_fault==1 && !produced);
    setup(0); edge(); DMA1->ISR|=DMA_ISR_TCIF1;
    DMA1_Channel1_IRQHandler(); assert(queue_fault==2 && !produced && dma_late_flags==1);
    setup(0); edge(); DMA1_Channel2->CNDTR--;
    DMA1_Channel1_IRQHandler(); assert(queue_fault==3 && !produced);
    setup(0);
    for (int i=0;i<4;++i) { edge(); DMA1_Channel1_IRQHandler(); }
    assert(queue_fault==4 && produced==3 && published==0);
    assert(!TIM6->CR1 && DAC1->DHR12R1==MID_CODE);
    setup(0); edge(); DWT->CYCCNT+=BLOCK_BUDGET_CYCLES;
    DMA1_Channel1_IRQHandler(); assert(queue_fault==5 && !produced);
    setup(0); edge(); DMA1_Channel1_IRQHandler();
    DWT->CYCCNT=timer_origin+4U*BLOCK_BUDGET_CYCLES;
    PendSV_Handler(); assert(queue_fault==6 && !published);
    puts("Проверены порядок отсчётов, вытеснение PendSV, переполнения счётчиков и шесть отказов.");
    return 0;
}
