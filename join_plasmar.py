"""Join PLASMAR summary rows to an NCBI Pathogen Detection export."""

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import NamedTemporaryFile


ASSEMBLY = re.compile(r'GC[AF]_[0-9]{9}\.[1-9][0-9]*')
STATUS = 'PLASMAR link status'


def read_table(path, delimiter, required):
    with path.open(encoding='utf-8-sig', newline='') as source:
        reader = csv.reader(source, delimiter=delimiter, strict=True)
        header = next(reader, [])
        if not header or any(not column.strip() for column in header):
            raise ValueError(f'{path}: expected a header with named columns')
        if len(set(header)) != len(header):
            raise ValueError(f'{path}: duplicate column names')
        missing = required.difference(header)
        if missing:
            raise ValueError(f'{path}: missing columns {", ".join(sorted(missing))}')

        rows = []
        for values in reader:
            if not values:
                continue
            if len(values) != len(header):
                raise ValueError(
                    f'{path}:{reader.line_num}: expected {len(header)} fields, '
                    f'found {len(values)}'
                )
            rows.append(dict(zip(header, values)))
        return header, rows


def read_id_map(path):
    if path is None:
        return {}
    _, rows = read_table(path, ',', {'ID', 'Assembly'})
    mapping = {}
    for row in rows:
        sample_id = row['ID'].strip()
        accession = row['Assembly'].strip()
        if not sample_id or not ASSEMBLY.fullmatch(accession):
            raise ValueError(f'{path}: each ID needs a versioned assembly accession')
        if sample_id in mapping:
            raise ValueError(f'{path}: repeated ID {sample_id!r}')
        if ASSEMBLY.fullmatch(sample_id) and sample_id != accession:
            raise ValueError(f'{path}: {sample_id} conflicts with {accession}')
        mapping[sample_id] = accession
    return mapping


def join(ncbi_header, ncbi_rows, report_header, report_rows, id_map):
    report_columns = {name: f'PLASMAR {name}' for name in report_header}
    if STATUS in report_columns.values():
        raise ValueError('PLASMAR report column conflicts with the link status column')
    added_columns = [STATUS, *report_columns.values()]
    if set(ncbi_header).intersection(added_columns):
        raise ValueError('NCBI input already contains PLASMAR output columns')

    by_accession = defaultdict(list)
    report_entries = []
    report_ids = {}
    for row in report_rows:
        sample_id = row['ID'].strip()
        if not sample_id:
            raise ValueError('PLASMAR summary contains an empty ID')
        accession = sample_id if ASSEMBLY.fullmatch(sample_id) else id_map.get(sample_id)
        fields = {report_columns[name]: value for name, value in row.items()}
        report_entries.append((accession, fields))
        if accession:
            if report_ids.setdefault(accession, sample_id) != sample_id:
                raise ValueError(f'Multiple PLASMAR IDs refer to {accession}')
            by_accession[accession].append(fields)

    def results():
        matched = set()
        for row in ncbi_rows:
            accession = row['Assembly'].strip()
            if accession in by_accession:
                matched.add(accession)
                for fields in by_accession[accession]:
                    yield {**row, STATUS: 'matched', **fields}
            elif ASSEMBLY.fullmatch(accession):
                yield {**row, STATUS: 'no_plasmar_row'}
            else:
                yield {**row, STATUS: 'no_versioned_assembly'}

        for accession, fields in report_entries:
            if accession not in matched:
                status = 'no_ncbi_row' if accession else 'unmapped_plasmar_id'
                yield {'Assembly': accession or '', STATUS: status, **fields}

    return [*ncbi_header, *added_columns], results()


def write_output(path, header, rows):
    temporary_path = None
    counts = Counter()
    try:
        with NamedTemporaryFile(
            mode='w', encoding='utf-8', newline='', dir=path.parent, delete=False
        ) as destination:
            temporary_path = Path(destination.name)
            writer = csv.DictWriter(destination, fieldnames=header)
            writer.writeheader()
            for row in rows:
                writer.writerow(row)
                counts[row[STATUS]] += 1
        temporary_path.replace(path)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ncbi', required=True, type=Path, help='Isolates Browser CSV')
    parser.add_argument('--plasmar', required=True, type=Path, help='PLASMAR_Summary.txt')
    parser.add_argument('--id-map', type=Path, help='Optional CSV with ID and Assembly columns')
    parser.add_argument('--output', required=True, type=Path, help='Joined output CSV')
    args = parser.parse_args()

    try:
        inputs = (args.ncbi, args.plasmar, args.id_map)
        if any(path and path.resolve() == args.output.resolve() for path in inputs):
            raise ValueError('Output path must differ from each input path')
        ncbi = read_table(args.ncbi, ',', {'Assembly'})
        report = read_table(args.plasmar, '\t', {'ID'})
        header, rows = join(*ncbi, *report, read_id_map(args.id_map))
        counts = write_output(args.output, header, rows)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f'{parser.prog}: {error}\n')

    print(f'Wrote {sum(counts.values())} rows to {args.output}', file=sys.stderr)
    for status, count in sorted(counts.items()):
        print(f'  {status}: {count}', file=sys.stderr)


if __name__ == '__main__':
    main()
