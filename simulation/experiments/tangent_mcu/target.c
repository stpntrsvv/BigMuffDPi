/* Стенд в CCM. Выбор разбиения и обмен данными находятся вне замера. */
#include "kernel.h"
#include "board.h"
#include "stm32g4xx.h"

model_t coefficients;
float samples[LENGTH], result[LENGTH];
volatile uint32_t cycles[LENGTH/BLOCK], summary[10], command;

static uint32_t crc(const volatile void *data, unsigned count)
{
    const volatile uint8_t *p=data;
    uint32_t c=~0U;
    while (count--) {
        c^=*p++;
        for (int i=0;i<8;++i) c=(c>>1)^((0U-(c&1))&0xedb88320U);
    }
    return ~c;
}

static inline uint32_t clock_read(void)
{
    __asm volatile ("" ::: "memory");
    uint32_t t=DWT->CYCCNT;
    __asm volatile ("" ::: "memory");
    return t;
}

int main(void)
{
    SCB->VTOR=CCMSRAM_BASE;
    __DSB();
    __ISB();
    board_init();
    SysTick->CTRL=0;
    __disable_irq();
    CoreDebug->DEMCR|=CoreDebug_DEMCR_TRCENA_Msk;
    DWT->CYCCNT=0;
    DWT->CTRL|=DWT_CTRL_CYCCNTENA_Msk;
    for (;;) {
        command=0x5555;
        uint32_t start=clock_read();
        while (command==0x5555)
            if (clock_read()-start>=12U*SystemCoreClock) NVIC_SystemReset();
        __DMB();
        uint32_t mask=command;
        if (mask>3 || coefficients.nq>NQ || coefficients.nx>NX ||
            !coefficients.end_a || coefficients.end_a>=coefficients.end_b ||
            coefficients.end_b>=coefficients.nq) NVIC_SystemReset();
        state_t state={0};
        unsigned done=0;
        for (int i=0;i<LENGTH;++i) result[i]=0;
        for (int i=0;i<LENGTH/BLOCK;++i) cycles[i]=0;
        for (int i=0;i<LENGTH;i+=BLOCK) {
            uint32_t t=clock_read();
            int n=process(&coefficients,&state,mask,samples+i,result+i,BLOCK);
            cycles[i/BLOCK]=clock_read()-t;
            done+=n;
            if (n!=BLOCK) break;
        }
        summary[0]=mask;
        summary[1]=done;
        summary[2]=state.corrections;
        summary[3]=state.evaluations;
        summary[4]=state.shortened;
        summary[5]=crc(&coefficients,sizeof coefficients);
        summary[6]=crc(samples,sizeof samples);
        summary[7]=crc(result,sizeof result);
        summary[8]=crc(cycles,sizeof cycles);
        summary[9]=crc(summary,9*sizeof(uint32_t));
        __DMB();
    }
}
