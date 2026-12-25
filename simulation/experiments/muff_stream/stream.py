"""Проверка сроков полубуфера с запущенными АЦП и внутренним ЦАП."""
from pathlib import Path
import argparse
import csv
import re
import struct
import subprocess
import wave
import zlib
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
BUILD=ROOT/'build/g474'
RAW=ROOT/'simulation/raw/muff_stream'
FIELDS='blocks maximum overruns dma_late dma_error dac_error underrun clip nonfinite holds fault conflict pending minimum_adc maximum_adc average_adc overrun_adc timer dac_mode replay input_crc ticks_crc period_crc stats_crc'.split()


def prepare(folder,mv):
    subprocess.run(['cmake','--build','--preset','g474','--target','muff_stream'],cwd=ROOT,check=True)
    folder.mkdir(exist_ok=False,parents=True)
    elf=BUILD/'muff_stream.elf'
    tools=Path(re.search(r'^ARM_CC:FILEPATH=(.*)$',(BUILD/'CMakeCache.txt').read_text(),re.M).group(1)).parent
    subprocess.run([tools/'arm-none-eabi-objcopy','-O','binary',elf,folder/'ram.bin'],check=True)
    data=(folder/'ram.bin').read_bytes()
    sp,pc=struct.unpack_from('<II',data)
    if not (sp==0x20018000 and pc&1 and 0x10000000<pc<0x10000000+len(data)<=0x10008000):
        raise ValueError('Неверный адрес стенда')
    symbols=subprocess.check_output([tools/'arm-none-eabi-nm','-S',elf],text=True)
    def addr(name,size):
        a,n=re.search(r'^(\w+) (\w+) B test_'+name+'$',symbols,re.M).groups()
        a=int(a,16)
        if int(n,16)!=size or not (0x20000000<=a<=0x20014000-size):
            raise ValueError(name)
        return hex(a)
    with wave.open(str(ROOT/'simulation/samples/e_major_chord/e_major_dry.wav')) as f:
        assert (f.getframerate(),f.getsampwidth(),f.getnchannels())==(48000,2,1)
        x=np.frombuffer(f.readframes(12000),'<i2').astype(float)
    x-=x.mean()
    x[-480:]*=np.linspace(1,0,480)
    x[:48]*=np.linspace(0,1,48)
    codes=np.rint(2048+x/np.max(abs(x))*mv*.001*4095/3.3)
    np.asarray(codes,dtype='<u2').tofile(folder/'stim.bin')
    ready=addr('done',4)
    script=f"""source [find interface/stlink.cfg]
source [find target/stm32g4x.cfg]
$_TARGETNAME configure -work-area-phys 0x20014000 -work-area-size 0x1000
adapter speed 1000
$_TARGETNAME configure -event reset-start {{adapter speed 1000}}
gdb_port disabled
tcl_port disabled
telnet_port disabled
init
if {{([lindex [read_memory 0xe0042000 32 1] 0] & 0xfff) != 0x469}} {{error "Unexpected chip ID"}}
set failed [catch {{
    reset halt
    load_image ram.bin 0x10000000 bin
    verify_image ram.bin 0x10000000 bin
    mww {ready} 0
    reg msp {hex(sp)}
    reg xpsr 0x01000000
    resume {hex(pc & ~1)}
    sleep 100
    if {{[lindex [read_memory {ready} 32 1] 0] != 0x5555}} {{error "Init failed"}}
    echo "RCC [read_memory 0x40021000 32 4] VTOR [read_memory 0xe000ed08 32 1]"
    load_image stim.bin {addr('input',24000)} bin
    mww {addr('mode',4)} {int(mv>0)}
    mww {ready} 0
    sleep 4400
    if {{[lindex [read_memory {ready} 32 1] 0] != 2}} {{error "Timeout"}}
    dump_image stats.bin {addr('summary',96)} 96
    dump_image ticks.bin {addr('ticks',24000)} 24000
    dump_image periods.bin {addr('periods',24000)} 24000
}} reason]
reset run
sleep 150
echo "VTOR [read_memory 0xe000ed08 32 1] CFSR/HFSR [read_memory 0xe000ed28 32 2]"
if {{$failed}} {{echo $reason; shutdown error}}
shutdown
"""
    (folder/'bench.cfg').write_text(script)


def collect(folder):
    raw=[(folder/(k+'.bin')).read_bytes() for k in ('stim','ticks','periods','stats')]
    info=struct.unpack('<24I',raw[-1])
    if [zlib.crc32(d) for d in raw[:3]+[raw[3][:92]]]!=list(info[20:]):
        raise ValueError('Ошибка CRC')
    t,periods=[np.frombuffer(d,'<u4') for d in raw[1:3]]
    assert len(t)==len(periods)==info[0]==6000
    assert info[17:19]==(3540,3) and t.max()==info[1] and sum(t>113312)==info[2]
    with (HERE/(folder.name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['ticks','period'])
        w.writerows(zip(t,periods))
    with (HERE/(folder.name+'_stats.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow([*FIELDS,'mean','period_min','period_max','period_delta'])
        w.writerow([*info,t.mean(),periods[1:].min(),periods.max(),int(periods.sum())-5999*113312])
    print(info,t.mean(),periods[1:].min(),periods.max())


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=('prepare','collect'))
    parser.add_argument('name')
    parser.add_argument('--mv',type=int,choices=[0,100,200],default=0)
    a=parser.parse_args()
    if not re.fullmatch('[a-zA-Z0-9_]+',a.name):
        raise ValueError('Имя серии')
    if a.action=='prepare':
        prepare(RAW/a.name,a.mv)
    else:
        collect(RAW/a.name)
