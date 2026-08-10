#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import csv
import gzip
import re


def parse_line(text, delimiter):
    if text == '':
        return []
    reader = csv.reader([text], delimiter=delimiter, quotechar='"', skipinitialspace=True)
    return next(reader)


def main():
    fn = 'L3600026_P120478553.hard-filtered.vcf.gz'
    out_fn = 'L3600026.txt'

    meta_info = {}
    col_order = {'INFO': [], 'FORMAT': []}
    header = []
    header_idx = {}

    meta_re = re.compile(r'^##([A-Z]+)=<(.+)>\s*$')

    with gzip.open(fn, 'rt', encoding='utf-8', errors='replace') as infile, open(out_fn, 'w', newline='', encoding='utf-8') as out:
        for line_number, raw_line in enumerate(infile, start=1):
            if line_number > 4000:
                break

            line = raw_line.rstrip('\r\n')
            if line == '':
                continue

            meta_match = meta_re.match(line)
            if meta_match:
                field, definition = meta_match.groups()
                defs = parse_line(definition, ',')

                rule_id = ''
                this_def = {}
                for dd in defs:
                    if '=' in dd:
                        key, val = dd.split('=', 1)
                    else:
                        key, val = dd, ''

                    val = val.strip()
                    if val.startswith('"') and val.endswith('"'):
                        val = val[1:-1]

                    if key == 'ID':
                        rule_id = val
                    else:
                        this_def[key] = val

                if field not in meta_info:
                    meta_info[field] = {}
                if rule_id and rule_id not in meta_info[field]:
                    meta_info[field][rule_id] = this_def
                    col_order.setdefault(field, []).append(rule_id)
                elif rule_id:
                    print(f'{field} {rule_id} exists!')
                continue

            if line.startswith('##'):
                print('Other header: ')
                print('\t' + line)
                continue

            if line.startswith('#'):
                header = line[1:].split('\t')
                header_idx = {name: idx for idx, name in enumerate(header)}

                out.write('\t'.join(['Chromosome', 'PositionStart', 'PositionEnd', 'vcfID', 'Ref', 'Alt', 'vcfQuality']))
                for col_in_info in col_order.get('INFO', []):
                    out.write('\tINFO:' + col_in_info)
                for col_in_format in col_order.get('FORMAT', []):
                    out.write('\tSample:' + col_in_format)
                out.write('\n')
                continue

            array = line.split('\t')
            out_values = {
                'Chromosome': array[header_idx['CHROM']],
                'PositionStart': array[header_idx['POS']],
                'vcfID': array[header_idx['ID']],
                'Ref': array[header_idx['REF']],
                'Alt': array[header_idx['ALT']],
                'vcfQuality': array[header_idx['QUAL']],
            }
            out_values['PositionEnd'] = str(int(out_values['PositionStart']) + len(out_values['Ref']) - 1)

            info_str = array[header_idx['INFO']]
            format_str = array[header_idx['FORMAT']]
            sample_str = array[9] if len(array) > 9 else ''

            info_array = parse_line(info_str, ';')
            format_array = parse_line(format_str, ':')
            sample_array = parse_line(sample_str, ':')

            info_data = {}
            for info_ele in info_array:
                if '=' in info_ele:
                    key, val = info_ele.split('=', 1)
                else:
                    key, val = info_ele, ''

                if val == '':
                    val = 'True'
                else:
                    val = val.strip()
                    if val.startswith('"') and val.endswith('"'):
                        val = val[1:-1]

                info_data[key] = val

            sample_data = {}
            for idx, key in enumerate(format_array):
                sample_data[key] = sample_array[idx] if idx < len(sample_array) else ''

            out.write('\t'.join([
                out_values['Chromosome'],
                out_values['PositionStart'],
                out_values['PositionEnd'],
                out_values['vcfID'],
                out_values['Ref'],
                out_values['Alt'],
                out_values['vcfQuality'],
            ]))

            for col_in_info in col_order.get('INFO', []):
                out.write('\t' + info_data.get(col_in_info, ''))
            for col_in_format in col_order.get('FORMAT', []):
                out.write('\t' + sample_data.get(col_in_format, ''))
            out.write('\n')

    print(f'Output written to {out_fn}')


if __name__ == '__main__':
    main()
