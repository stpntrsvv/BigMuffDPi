/* Общая карта памяти для STM32G474CE и RE. */
ENTRY(Reset_Handler)
MEMORY {
  FLASH (rx) : ORIGIN = 0x08000000, LENGTH = 512K
  RAM (rwx) : ORIGIN = 0x20000000, LENGTH = 128K
}
PHDRS { rom PT_LOAD FLAGS(5); dsp PT_LOAD FLAGS(5); data PT_LOAD FLAGS(6); }
_estack = ORIGIN(RAM) + LENGTH(RAM);
SECTIONS {
  .isr_vector : { KEEP(*(.isr_vector)) } > FLASH :rom
  .text : {
    *(.text .text.*)
    KEEP(*(.init)) KEEP(*(.fini))
    *(.rodata .rodata.*)
    . = ALIGN(4);
  } > FLASH :rom
  .ARM.extab : { *(.ARM.extab* .gnu.linkonce.armextab.*) } > FLASH :rom
  .ARM.exidx : {
    __exidx_start = .;
    *(.ARM.exidx* .gnu.linkonce.armexidx.*)
    __exidx_end = .;
  } > FLASH :rom
  .preinit_array : {
    __preinit_array_start = .;
    KEEP(*(.preinit_array*))
    __preinit_array_end = .;
  } > FLASH :rom
  .init_array : {
    __init_array_start = .;
    KEEP(*(SORT(.init_array.*))) KEEP(*(.init_array))
    __init_array_end = .;
  } > FLASH :rom
  .fini_array : {
    __fini_array_start = .;
    KEEP(*(SORT(.fini_array.*))) KEEP(*(.fini_array))
    __fini_array_end = .;
  } > FLASH :rom
  /* Reset_Handler копирует и данные, и функции DSP одним диапазоном. */
  .ram_code : ALIGN(8) {
    _sdata = .;
    *(.RamFunc .RamFunc.*)
    . = ALIGN(8);
  } > RAM AT> FLASH :dsp
  .data : ALIGN(8) {
    *(.data .data.*)
    . = ALIGN(4);
    _edata = .;
  } > RAM AT> FLASH :data
  _sidata = LOADADDR(.data) - SIZEOF(.ram_code);
  ASSERT(!SIZEOF(.ram_code) || _sidata == LOADADDR(.ram_code), "Invalid SRAM copy range")
  .bss (NOLOAD) : {
    . = ALIGN(4);
    _sbss = .;
    *(.bss .bss.*) *(COMMON)
    . = ALIGN(8);
    _ebss = .;
    end = .;
    _end = .;
  } > RAM :data
  ASSERT(_ebss + 4096 <= _estack, "Stack space below 4 KiB")
}
