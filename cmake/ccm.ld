/* Стенд в SRAM. Для режима CCM выделяем отдельную область для кода. */
ENTRY(Reset_Handler)
MEMORY {
  CODE (rx) : ORIGIN = 0x10000000, LENGTH = 32K
  RAM (rw) : ORIGIN = 0x20000000, LENGTH = 96K
}
PHDRS { code PT_LOAD FLAGS(5); data PT_LOAD FLAGS(6); }
_estack = ORIGIN(RAM) + LENGTH(RAM);
SECTIONS {
  .isr_vector : { KEEP(*(.isr_vector)) } >CODE :code
  .text : {
    *(.text .text.* .RamFunc .RamFunc.*)
    *(.rodata .rodata.*)
    KEEP(*(.init)) KEEP(*(.fini))
    . = ALIGN(4);
  } >CODE :code
  .ARM.exidx : { __exidx_start = .; *(.ARM.exidx*) __exidx_end = .; } >CODE :code
  .init_array : {
    __preinit_array_start = .; KEEP(*(.preinit_array*)) __preinit_array_end = .;
    __init_array_start = .; KEEP(*(.init_array*)) __init_array_end = .;
    __fini_array_start = .; KEEP(*(.fini_array*)) __fini_array_end = .;
  } >CODE :code
  .data : { _sdata = .; *(.data .data.*) . = ALIGN(4); _edata = .; } >RAM AT>CODE :data
  _sidata = LOADADDR(.data);
  .bss (NOLOAD) : {
    _sbss = .; *(.bss .bss.*) *(COMMON)
    . = ALIGN(8); _ebss = .; end = .; _end = .;
  } >RAM :NONE
  ASSERT(_ebss + 4096 <= _estack, "Stack space below 4 KiB")
}
