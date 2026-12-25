/* WeAct G474. CCM доступна также в верхней части SRAM, исключаем этот
   диапазон из размещения стека, буферов DMA и прочих данных .bss. */
ENTRY(Reset_Handler)
MEMORY {
  FLASH (rx) : ORIGIN = DEFINED(__ram_boot) ? 0x20010000 : 0x08000000, LENGTH = DEFINED(__ram_boot) ? 16K : 512K
  CCM (rwx) : ORIGIN = 0x10000000, LENGTH = 32K
  RAM (rw) : ORIGIN = 0x20000000, LENGTH = 96K
}
PHDRS { rom PT_LOAD FLAGS(5); code PT_LOAD FLAGS(5); data PT_LOAD FLAGS(6); }
_estack = ORIGIN(RAM) + LENGTH(RAM);
SECTIONS {
  .isr_vector : { KEEP(*(.isr_vector)) } > FLASH :rom
  /* Эти две функции выполняются до копирования кода. */
  .boot : {
    KEEP(*(.text.Reset_Handler))
    KEEP(*(.text.SystemInit))
    . = ALIGN(8);
  } > FLASH :rom
  .ARM.extab : { *(.ARM.extab* .gnu.linkonce.armextab.*) } > FLASH :rom
  .ARM.exidx : {
    __exidx_start = .; *(.ARM.exidx* .gnu.linkonce.armexidx.*) __exidx_end = .;
  } > FLASH :rom
  .init_array : {
    __preinit_array_start = .; KEEP(*(.preinit_array*)) __preinit_array_end = .;
    __init_array_start = .; KEEP(*(SORT(.init_array.*))) KEEP(*(.init_array)) __init_array_end = .;
    __fini_array_start = .; KEEP(*(SORT(.fini_array.*))) KEEP(*(.fini_array)) __fini_array_end = .;
    . = ALIGN(8);
  } > FLASH :rom
  /* Штатный Reset_Handler копирует весь диапазон [_sdata, _edata). */
  .text : ALIGN(8) {
    _sdata = .;
    *(.text .text.* .RamFunc .RamFunc.* .rodata .rodata.*)
    KEEP(*(.init)) KEEP(*(.fini))
    . = ALIGN(8);
  } > CCM AT> FLASH :code
  .data : ALIGN(8) {
    *(.data .data.*)
    . = ALIGN(4);
    _edata = .;
  } > CCM AT> FLASH :data
  _sidata = LOADADDR(.text);
  ASSERT(LOADADDR(.data) - _sidata == ADDR(.data) - _sdata, "CCM copy range")
  .bss (NOLOAD) : {
    . = ALIGN(4);
    _sbss = .;
    *(.bss .bss.*) *(COMMON)
    . = ALIGN(8);
    _ebss = .;
    end = .;
    _end = .;
  } > RAM :NONE
  ASSERT(!DEFINED(__ram_boot) || _ebss <= 0x20010000, "RAM boot overlaps BSS")
  ASSERT(_ebss + 4096 <= _estack, "Stack space below 4 KiB")
}
