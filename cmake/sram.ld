/* Отладочный стенд. Файл ELF полностью размещается в SRAM1 и SRAM2. */
ENTRY(Reset_Handler)
MEMORY { RAM (rwx) : ORIGIN = 0x20000000, LENGTH = 96K }
PHDRS { code PT_LOAD FLAGS(5); data PT_LOAD FLAGS(6); }
_estack = ORIGIN(RAM) + LENGTH(RAM);
SECTIONS {
  .isr_vector : { KEEP(*(.isr_vector)) } >RAM :code
  .text : {
    *(.text .text.* .RamFunc .RamFunc.*)
    *(.rodata .rodata.*)
    KEEP(*(.init)) KEEP(*(.fini))
    . = ALIGN(4);
  } >RAM :code
  .ARM.exidx : { __exidx_start = .; *(.ARM.exidx*) __exidx_end = .; } >RAM :code
  .init_array : {
    __preinit_array_start = .; KEEP(*(.preinit_array*)) __preinit_array_end = .;
    __init_array_start = .; KEEP(*(.init_array*)) __init_array_end = .;
    __fini_array_start = .; KEEP(*(.fini_array*)) __fini_array_end = .;
  } >RAM :code
  .data : { _sdata = .; *(.data .data.*) . = ALIGN(4); _edata = .; } >RAM :data
  _sidata = _sdata;
  .bss (NOLOAD) : {
    _sbss = .; *(.bss .bss.*) *(COMMON)
    . = ALIGN(8); _ebss = .; end = .; _end = .;
  } >RAM :data
  ASSERT(_ebss + 4096 <= _estack, "Stack space below 4 KiB")
}
