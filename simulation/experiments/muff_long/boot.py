"""Короткая проверка запуска с переносом кода из SRAM в CCM, без записи Flash."""
import argparse
from pathlib import Path
import re
import struct
import subprocess

ROOT = Path(__file__).resolve().parents[3]
BUILD = ROOT/'build/g474'
FIELDS = ('block_count produced published queue_fault queue_peak min_copy_margin '
          'min_store_margin dma_late_flags dma_transfer_errors deadline_overruns '
          'maximum_block_cycles dac_clip_count nonfinite_count').split()


def prepare(model):
    tag = 'muff_boot_'+model
    subprocess.run(['cmake','--build','--preset','g474','--target',tag],cwd=ROOT,check=True)
    elf = BUILD/(tag+'.elf')
    path = BUILD/tag
    path.mkdir(exist_ok=True)
    cache = (BUILD/'CMakeCache.txt').read_text()
    tools = Path(re.search(r'^ARM_CC:FILEPATH=(.*)$',cache,re.M).group(1)).parent
    subprocess.run([tools/'arm-none-eabi-objcopy','-O','binary',elf,path/'ram.bin'],check=True)
    image = (path/'ram.bin').read_bytes()
    sp, pc = struct.unpack_from('<II',image)
    if sp!=0x20018000 or not pc&1 or not 0x20010000<pc<0x20010000+len(image)<=0x20014000:
        raise ValueError('Неверное размещение загрузочного образа')
    syms = subprocess.check_output([tools/'arm-none-eabi-nm','-S',elf],text=True)
    reads = []
    for field in FIELDS:
        addr = int(re.search(r'^(\w+) 00000004 [bd] '+field+'$',syms,re.M).group(1),16)
        if not (0x20000000<=addr<0x20010000 or 0x10000000<=addr<0x10008000):
            raise ValueError(field)
        reads.append(f'    echo "{field} [read_memory {hex(addr)} 32 1]"')
    script = f"""source [find interface/stlink.cfg]
source [find target/stm32g4x.cfg]
$_TARGETNAME configure -work-area-phys 0x20014000 -work-area-size 0x1000
adapter speed 1000
$_TARGETNAME configure -event reset-start {{adapter speed 1000}}
gdb_port disabled
tcl_port disabled
telnet_port disabled
init
if {{([lindex [read_memory 0xe0042000 32 1] 0]&0xfff)!=0x469}} {{error "Unexpected chip ID"}}
set failed [catch {{
    reset halt
    load_image ram.bin 0x20010000 bin
    verify_image ram.bin 0x20010000 bin
    mww 0xe000ed08 0x20010000
    reg msp {hex(sp)}
    reg xpsr 0x01000000
    resume {hex(pc & ~1)}
    sleep 4300
    halt
    echo "VTOR/test [read_memory 0xe000ed08 32 1] CFSR/HFSR [read_memory 0xe000ed28 32 2]"
    echo "DAC/MCR [read_memory 0x5000083c 32 1]"
{chr(10).join(reads)}
}} reason]
reset run
sleep 150
echo "VTOR [read_memory 0xe000ed08 32 1] CFSR/HFSR [read_memory 0xe000ed28 32 2]"
if {{$failed}} {{echo $reason; shutdown error}}
shutdown
"""
    (path/'bench.cfg').write_text(script)
    print(path)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('model',choices=['runtime','dynamic'])
    prepare(p.parse_args().model)
