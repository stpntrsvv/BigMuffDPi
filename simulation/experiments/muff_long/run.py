"""Подготовка и контроль непрерывной передачи 12-битных кодов через SWD."""
from pathlib import Path
import argparse
import csv
import hashlib
import re
import struct
import subprocess
import sys
import zlib
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
RAW=ROOT/'simulation/raw/muff_long'
BUILD=ROOT/'build/g474'
sys.path.insert(0,str(ROOT/'paper/muff'))
# guitars.py импортирует собственный модуль run из muff_boundary.
from guitars import load,sources

FRAMES=16000
BANK=18000
BUDGET=113312
KEYS=('blocks maximum overruns dma_late dma_error dac_error underrun clips nonfinite holds fault '
      'conflicts pending minimum_code maximum_code mean_code adc_overrun timer dac_mode chunks '
      'period_min period_max time_lo time_hi monitor_max monitor_late wrong_order worst_block '
      'status adaptive crc_log crc_summary').split()


def prepare(path,stem,mv,start,count,speed,early,queued=False):
    target='muff_queue' if queued else ('muff_early' if early else 'muff_long')
    subprocess.run(['cmake','--build','--preset','g474','--target',target],cwd=ROOT,check=True)
    path.mkdir(parents=True,exist_ok=False)
    cache=(BUILD/'CMakeCache.txt').read_text()
    tools=Path(re.search(r'^ARM_CC:FILEPATH=(.*)$',cache,re.M).group(1)).parent
    elf=BUILD/(target+'.elf')
    subprocess.run([tools/'arm-none-eabi-objcopy','-O','binary',elf,path/'ram.bin'],check=True)
    image=(path/'ram.bin').read_bytes()
    sp,pc=struct.unpack_from('<II',image)
    if not (sp==0x20018000 and pc&1 and 0x10000000<pc<0x10000000+len(image)<=0x10008000):
        raise ValueError('Неверный образ CCM')
    symbols=subprocess.check_output([tools/'arm-none-eabi-nm','-S',elf],text=True)
    def addr(name,size):
        a,n=re.search(r'^(\w+) (\w+) B replay_'+name+'$',symbols,re.M).groups()
        a=int(a,16)
        if int(n,16)!=size or not 0x20000000<=a<=sp-4096-size:
            raise ValueError(name)
        return hex(a)
    signal,rate,sha=load(sources()[stem])
    if not (0<=start and 4<=count<=860 and (start+count)*FRAMES<=len(signal)):
        raise ValueError('Проверить длину')
    codes=np.rint(2048+signal[start*FRAMES:(start+count)*FRAMES]*(mv*.001*4095/3.3)).astype('<u2')
    assert codes.min()>=1792 and codes.max()<=2303
    words=(codes-1792).reshape(count,-1,8)
    packed=np.empty((count,FRAMES//8,9),'u1')
    packed[:,:,:8]=words&255
    packed[:,:,8]=np.packbits((words>>8).astype('u1'),axis=2,bitorder='little')[:,:,0]
    restored=packed[:,:,:8].astype('u2')+256*np.unpackbits(packed[:,:,8:],axis=2,bitorder='little').astype('u2')
    assert np.array_equal(words,restored)
    with (path/'input.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['stem','mv','start','count','source_rate','source_hash','code_hash','image_hash','speed'])
        w.writerow([stem,mv,start,count,rate,sha,hashlib.sha256(codes).hexdigest(),hashlib.sha256(image).hexdigest(),speed])
    for i,chunk in enumerate(packed):
        chunk.tofile(path/f'in{i}.bin')
    ready=addr('status',4)
    phase_cmd='dump_image phase.bin '+addr('phase',32)+' 32' if early else ''
    if queued:
        phase_cmd='dump_image queue.bin '+addr('queue',48)+' 48'
    script=f"""source [find interface/stlink.cfg]
source [find target/stm32g4x.cfg]
$_TARGETNAME configure -work-area-phys 0x20014000 -work-area-size 0x1000
adapter speed 1000
$_TARGETNAME configure -event reset-start {{adapter speed 1000}}
gdb_port disabled
tcl_port disabled
telnet_port disabled
init
if {{([lindex [read_memory 0xe0042000 32 1] 0]&0xfff)!=0x469}} {{error "Unexpected chip ID"}}
proc read1 {{a}} {{return [lindex [read_memory $a 32 1] 0]}}
set failed [catch {{
    reset halt
    load_image ram.bin 0x10000000 bin
    verify_image ram.bin 0x10000000 bin
    mww {ready} 0
    reg msp {hex(sp)}
    reg xpsr 0x01000000
    resume {hex(pc & ~1)}
    sleep 100
    if {{[read1 {ready}]!=0x5555}} {{error "Init failed"}}
    echo "RCC [read_memory 0x40021000 32 4] VTOR [read1 0xe000ed08]"
    mww {addr('count',4)} {count}
    adapter speed {speed}
    for {{set i 0}} {{$i<{count}}} {{incr i}} {{
        set slot [expr {{$i%4}}]
        set flag [expr {{{addr('seq',16)}+4*$slot}}]
        set dst [expr {{{addr('data',4*BANK)}+{BANK}*$slot}}]
        for {{set j 0}} {{$j<160}} {{incr j}} {{
            if {{[read1 $flag]==0}} {{break}}
            sleep 5
        }}
        if {{$j>=160}} {{error "Slot timeout"}}
        if {{$i>=4 && [read1 {ready}]!=1}} {{echo "Queue stopped at $i"; break}}
        load_image in$i.bin $dst bin
        mww $flag [expr {{$i+1}}]
        if {{$i==3}} {{mww {ready} 1}}
        if {{$i%60==59}} {{echo "Loaded [expr {{$i+1}}]/{count}"}}
    }}
    for {{set j 0}} {{$j<300}} {{incr j}} {{
        if {{[read1 {ready}]==0x7777}} {{break}}
        sleep 10
    }}
    if {{$j>=300}} {{error "Completion timeout"}}
    adapter speed 1000
    {phase_cmd}
    dump_image stats.bin {addr('summary',128)} 128
    dump_image blocks.bin {addr('log',860*16)} {count*16}
}} reason]
reset run
sleep 150
echo "VTOR [read1 0xe000ed08] CFSR/HFSR [read_memory 0xe000ed28 32 2]"
if {{$failed}} {{echo $reason; shutdown error}}
shutdown
"""
    (path/'bench.cfg').write_text(script)


def collect(path):
    meta=next(csv.DictReader((path/'input.csv').open()))
    n=int(meta['count'])
    raw=(path/'stats.bin').read_bytes()
    s=dict(zip(KEYS,struct.unpack('<32I',raw)))
    data=(path/'blocks.bin').read_bytes()[:s['chunks']*16]
    if zlib.crc32(raw[:124])!=s['crc_summary'] or zlib.crc32(data)!=s['crc_log']:
        raise ValueError('Не совпала контрольная сумма результатов')
    logs=np.frombuffer(data,'<u4').reshape(-1,4)
    errors=[i for i,r in enumerate(logs) if zlib.crc32((path/f'in{i}.bin').read_bytes())!=r[0]]
    if (path/'queue.bin').exists():
        record=(path/'queue.bin').read_bytes()
        queue=struct.unpack('<5I2iIi3I',record)
        if zlib.crc32(record[:44])!=queue[-1]:
            raise ValueError('Повреждены данные очереди')
        s.update(zip(('produced published checked_slots queue_peak queue_fault min_copy_margin '
                      'min_store_margin irq_count irq_delta dac_samples queue_depth queue_crc').split(),queue))
        print('Очередь',queue)
    print(path.name,'CRC',errors[:10],s,flush=True)
    if errors or s['status']!=2 or s['blocks']!=500*n or s['chunks']!=n or s['timer']!=3540 or s['dac_mode']!=3:
        raise RuntimeError('Серия недействительна')
    if 'queue_crc' in s:
        from queue_checks import check_queue
        check_queue(s)
    assert int(logs[:,1].max())==s['maximum'] and logs[-1,3]==s['overruns']
    s['period_delta']=s['time_lo']+(s['time_hi']<<32)-(s['blocks']-1)*BUDGET
    s['average']=logs[:,2].sum()/s['blocks']
    if (path/'phase.bin').exists():
        raw_phase=(path/'phase.bin').read_bytes()
        state=struct.unpack('<ii6I',raw_phase)
        assert zlib.crc32(raw_phase[:28])==state[-1]
        s.update(zip('min_input_margin min_output_margin late_inputs late_groups late_blocks phase_worst_index phase_first phase_crc'.split(),state))
        print('Запас, число опозданий и положение худшей группы',state)
    print('Среднее',s['average'],'отклонение от периода',s['period_delta'])
    with (HERE/(path.name+'_summary.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow([*meta,*s])
        w.writerow([*meta.values(),*s.values()])
    np.savetxt(HERE/(path.name+'_chunks.csv'),logs,fmt='%d',delimiter=',',
               header='input_crc,maximum,total,cumulative_overruns',comments='')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=('prepare','collect'))
    p.add_argument('name')
    p.add_argument('--stem',choices=('l','r','answer'),default='l')
    p.add_argument('--mv',type=int,choices=(100,200),default=200)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--count',type=int,default=860)
    p.add_argument('--speed',type=int,choices=(1800,4000),default=4000)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument('--early',action='store_true')
    mode.add_argument('--queued',action='store_true')
    a=p.parse_args()
    if not re.fullmatch('[a-z0-9_]+',a.name):
        raise ValueError('Имя серии')
    if a.action=='prepare':
        prepare(RAW/a.name,a.stem,a.mv,a.start,a.count,a.speed,a.early,a.queued)
    else:
        collect(RAW/a.name)
