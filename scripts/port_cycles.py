"""Тест SRAM на STM32G474. Без --run только готовит сценарий для OpenOCD."""
import argparse
from pathlib import Path
import re
import struct
import zlib
import subprocess
import wave
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT/'build/g474'
CHUNK=12000
BASE=0x20000000


def prepare(mode, peak, capture=False):
    target=('capture_' if capture else 'port_')+mode
    subprocess.run(['cmake','--build','--preset','g474','--target',target],check=True,cwd=ROOT)
    cache=(BUILD/'CMakeCache.txt').read_text()
    tools=Path(re.search(r'^ARM_CC:FILEPATH=(.*)$',cache,re.M).group(1)).parent
    elf=BUILD/f'{target}.elf'
    folder=BUILD/(('capture_' if capture else 'cycles_')+f'{mode}_{peak}')
    folder.mkdir(exist_ok=True)
    binary=folder/'ram.bin'
    subprocess.run([tools/'arm-none-eabi-objcopy','-O','binary',elf,binary],check=True)
    raw=binary.read_bytes()
    origin=0x10000000 if mode=='ccm' else BASE
    sp,pc=struct.unpack_from('<II',raw)
    if sp != BASE+96*1024 or not (origin < pc < origin+len(raw) <= origin+0x8000) or not pc&1:
        raise ValueError('Образ не соответствует карте SRAM')
    nm=subprocess.check_output([tools/'arm-none-eabi-nm','-S',elf],text=True)
    def address(name,length):
        addr,size=re.search(r'^(\w+) (\w+) B '+name+'$',nm,re.M).groups()
        addr=int(addr,16)
        if int(size,16)!=length or not (BASE <= addr <= sp-length):
            raise ValueError(name)
        return hex(addr)
    ready=address('port_ready',4)
    data=address('port_input',CHUNK*4)
    cycles=address('port_cycles',CHUNK//32*4)
    stats=address('port_stats',6*4)
    output_cmd=''
    if capture:
        crc=address('port_crc',16)
        output_cmd=f'dump_image out$i.bin {data} {CHUNK*4}\n        dump_image crc$i.bin {crc} 16'
    with wave.open(str(ROOT/'simulation/samples/e_major_chord/e_major_dry.wav')) as f:
        assert (f.getnframes(),f.getframerate(),f.getnchannels(),f.getsampwidth())==(192000,48000,1,2)
        x=np.frombuffer(f.readframes(192000),'<i2').astype(float)
    x-=np.mean(x)
    x=np.asarray(x*(peak/1000/np.max(abs(x))),'<f4')
    for i,chunk in enumerate(x.reshape(-1,CHUNK)):
        chunk.tofile(folder/f'in{i}.bin')
    script=f"""source [find interface/stlink.cfg]
source [find target/stm32g4x.cfg]
# Проверка CRC загружает свой код в SRAM. Оставляем векторы стенда нетронутыми.
$_TARGETNAME configure -work-area-phys 0x20010000 -work-area-size 0x1000
adapter speed 1000
$_TARGETNAME configure -event reset-start {{adapter speed 1000}}
gdb_port disabled
tcl_port disabled
telnet_port disabled
init
proc wait_ready {{}} {{
    for {{set i 0}} {{$i < 500}} {{incr i}} {{
        if {{[lindex [read_memory {ready} 32 1] 0] == 1}} {{return}}
        sleep 10
    }}
    error "SRAM timeout"
}}
if {{([lindex [read_memory 0xe0042000 32 1] 0] & 0xfff) != 0x469}} {{error "Unexpected chip ID"}}
set failed [catch {{
    reset halt
    load_image ram.bin {hex(origin)} bin
    verify_image ram.bin {hex(origin)} bin
    mww {ready} 0
    reg msp {hex(sp)}
    reg xpsr 0x01000000
    resume {hex(pc & ~1)}
    wait_ready
    echo "RCC [read_memory 0x40021000 32 4] VTOR [read_memory 0xe000ed08 32 1]"
    for {{set i 0}} {{$i < 16}} {{incr i}} {{
        load_image in$i.bin {data} bin
        mww {ready} 0
        sleep 400
        wait_ready
        dump_image cycles$i.bin {cycles} 1500
        dump_image stats$i.bin {stats} 24
        {output_cmd}
    }}
}} reason]
reset run
sleep 100
echo "VTOR [read_memory 0xe000ed08 32 1] CFSR/HFSR [read_memory 0xe000ed28 32 2]"
if {{$failed}} {{echo $reason; shutdown error}}
shutdown
"""
    (folder/'bench.cfg').write_text(script)
    return folder


def measure(folder):
    for pat in ('cycles*.bin','stats*.bin','out*.bin','crc*.bin'):
        for f in folder.glob(pat):
            f.unlink()
    subprocess.run(['openocd','-f','bench.cfg'],cwd=folder,check=True)
    summarize(folder)


def verify_capture(folder):
    for i in range(16):
        expected = struct.unpack('<4I', (folder/f'crc{i}.bin').read_bytes())
        for name, crc in zip(('in', 'out', 'cycles', 'stats'), expected):
            if zlib.crc32((folder/f'{name}{i}.bin').read_bytes()) != crc:
                raise RuntimeError(f'Ошибка CRC в порции {i+1}, массив {name}')


def summarize(folder):
    stats=np.vstack([np.fromfile(folder/f'stats{i}.bin','<u4') for i in range(16)])
    t=np.concatenate([np.fromfile(folder/f'cycles{i}.bin','<u4') for i in range(16)])
    if stats.shape!=(16,6) or not np.array_equal(stats[:,0],np.arange(1,17)) or len(t)!=6000 or not t.min():
        raise RuntimeError('Неполные или недостоверные данные DWT')
    if folder.name.startswith('capture_'):
        verify_capture(folder)
        chunks = [np.fromfile(folder/f'out{i}.bin','<f4') for i in range(16)]
        if any(len(chunk)!=CHUNK or not np.isfinite(chunk).all() for chunk in chunks):
            raise RuntimeError('Повреждены данные выхода DSP')
        np.concatenate(chunks).tofile(folder/'output.f32')
    np.savetxt(folder/'cycles.csv',t,fmt='%d',header='cycles',comments='')
    np.savetxt(folder/'stats.csv',stats,fmt='%d',delimiter=',',header='chunk,holds,fault,bad,clips,adaptive',comments='')
    print(f'Среднее {t.mean():.1f}, максимум {t.max()}, блоков сверх бюджета {sum(t>113312)} из 6000')
    print(f'Сбросы модели {stats[-1,1]}, нечисловые выходы {stats[:,3].sum()}, за шкалой ЦАП {stats[:,4].sum()}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['linear','dynamic','hold','trend','guard','split','ccm'])
    parser.add_argument('--capture',action='store_true',help='Считать выход ядра после замера')
    parser.add_argument('--mv',type=int,choices=[25,100,200],default=100)
    parser.add_argument('--run',action='store_true',help='Запустить стенд в SRAM по SWD')
    args=parser.parse_args()
    work=prepare(args.mode,args.mv,args.capture)
    print(work)
    if args.run:
        measure(work)
