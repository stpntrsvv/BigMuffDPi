/* Стенд SWD. Данные приходят в SRAM между порциями непрерывного сигнала. */
#include "audio_engine.h"
#include "board.h"
#include "composed_pedal.h"
#include "stm32g4xx.h"

enum { BLOCK = 32, CHUNK = 12000, BLOCKS = CHUNK / BLOCK };
_Static_assert(CHUNK % BLOCK == 0, "Неполный блок");

float port_input[CHUNK];
volatile uint32_t port_cycles[BLOCKS];
volatile uint32_t port_stats[6];
volatile uint32_t port_ready;

#ifdef PORT_CAPTURE
volatile uint32_t port_crc[4];

/* CRC-32 для проверки передачи по SWD. Выполняется вне замера DWT. */
static uint32_t checksum(const volatile void *data, uint32_t length)
{
    const volatile uint8_t *p = data;
    uint32_t crc = UINT32_MAX;
    while (length--) {
        crc ^= *p++;
        for (unsigned bit = 0; bit < 8; ++bit)
            crc = (crc >> 1) ^ ((0U - (crc & 1U)) & 0xedb88320U);
    }
    return ~crc;
}
#endif

static inline uint32_t stamp(void)
{
    __asm volatile ("" ::: "memory");
    const uint32_t t = DWT->CYCCNT;
    __asm volatile ("" ::: "memory");
    return t;
}

int main(void)
{
#ifdef PORT_CCM
    SCB->VTOR = CCMSRAM_BASE;
#else
    SCB->VTOR = SRAM1_BASE;
#endif
    __DSB();
    __ISB();
    board_init();
    SysTick->CTRL = 0;
    __disable_irq();
    CoreDebug->DEMCR |= CoreDebug_DEMCR_TRCENA_Msk;
    DWT->CYCCNT = 0;
    DWT->CTRL |= DWT_CTRL_CYCCNTENA_Msk;
    audio_engine_init();
    float output[BLOCK];
    uint32_t chunks = 0;
    for (;;) {
        port_ready = 1;
#ifdef PORT_CAPTURE
        /* При потере SWD вернуться в основную прошивку через 12 с. */
        const uint32_t started = stamp();
        while (port_ready) {
            if (stamp() - started >= 12U * SystemCoreClock) NVIC_SystemReset();
        }
#else
        while (port_ready) __NOP();
#endif
        __DMB();
#ifdef PORT_CAPTURE
        port_crc[0] = checksum(port_input, sizeof port_input);
#endif
        uint32_t clips = 0, bad = 0;
        for (unsigned b = 0; b < BLOCKS; ++b) {
            const uint32_t t = stamp();
            audio_engine_process(&port_input[b * BLOCK], output, BLOCK);
            port_cycles[b] = stamp() - t;
            for (unsigned i = 0; i < BLOCK; ++i) {
#ifdef PORT_CAPTURE
                /* Вход блока уже прочитан. Забираем выход по SWD после порции. */
                ((volatile float *)port_input)[b * BLOCK + i] = output[i];
#endif
                union { float f; uint32_t u; } sample = { .f = output[i] };
                if ((sample.u & 0x7f800000u) == 0x7f800000u) ++bad;
                const float code = 2048.0f + sample.f * (4095.0f / 3.3f);
                if (code < 0 || code > 4095) ++clips;
            }
        }
        port_stats[0] = ++chunks;
        port_stats[1] = composed_pedal_hold_count();
        port_stats[2] = composed_pedal_fault_stage();
        port_stats[3] = bad;
        port_stats[4] = clips;
        port_stats[5] = composed_pedal_adaptive_count();
#ifdef PORT_CAPTURE
        port_crc[1] = checksum(port_input, sizeof port_input);
        port_crc[2] = checksum(port_cycles, sizeof port_cycles);
        port_crc[3] = checksum(port_stats, sizeof port_stats);
#endif
        __DMB();
    }
}
