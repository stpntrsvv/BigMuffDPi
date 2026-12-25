"""Проверка работы очереди по данным прогона и контрольным записям."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = {'qtest1': 'stress1', 'qtest2': 'stress2', 'qleft': 'left200',
         'qright': 'right200', 'qanswer': 'answer200'}


def check_queue(row):
    def value(key):
        return int(row[key])

    blocks = value('blocks')
    if any(value(k) != blocks for k in ('produced', 'published', 'checked_slots')):
        raise ValueError('Не совпали числа принятых, подготовленных и прошедших DMA блоков')
    if value('irq_count') != blocks + 4 or abs(value('irq_delta')) >= 3541:
        raise ValueError('Нарушен ритм прерываний')
    if not (1 <= value('queue_peak') < value('queue_depth') == 4 and value('dac_samples') == 128):
        raise ValueError('Нарушены границы очереди')
    if min(value('min_copy_margin'), value('min_store_margin')) <= 0:
        raise ValueError('Пропущен срок чтения входа или записи выхода')
    for key in ('queue_fault', 'wrong_order', 'dma_late', 'dma_error', 'dac_error',
                'underrun', 'adc_overrun', 'conflicts', 'holds', 'clips', 'nonfinite', 'fault'):
        if value(key):
            raise ValueError(f'{key} = {value(key)}')


def read(tag):
    with (HERE / f'{tag}_summary.csv').open() as f:
        row, = csv.DictReader(f)
    return row


def crcs(tag):
    with (HERE / f'{tag}_chunks.csv').open() as f:
        return [r['input_crc'] for r in csv.DictReader(f)]


def compare(tag):
    base = PAIRS[tag]
    before, after = read(base), read(tag)
    check_queue(after)
    for key in ('code_hash', 'source_hash', 'stem', 'start', 'count', 'blocks',
                'timer', 'dac_mode', 'speed', 'mv', 'adaptive'):
        if before[key] != after[key]:
            raise ValueError(f'{tag} и {base} расходятся по {key}')
    if crcs(base) != crcs(tag):
        raise ValueError(f'{tag} и {base} получили разные порции')
    return after


if __name__ == '__main__':
    import sys
    tags = sys.argv[1:] or list(PAIRS)
    results = [compare(tag) for tag in tags]
    if len({r['image_hash'] for r in results}) != 1:
        raise ValueError('Для сравнения нужны одинаковые образы контроллера')
    for tag, r in zip(tags, results):
        print(tag, r['blocks'], 'блоков, запас выхода', r['min_store_margin'], 'тактов')
