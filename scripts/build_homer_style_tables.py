#!/usr/bin/env python3
"""Build the six reviewer tables from the submitted regional lists and saved HOMER runs."""
import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from zipfile import ZipFile
from lxml import etree, html

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports/tables/HOMER_motif_tables_20261117'
REV = ROOT / 'results/reviewer_revision_20261108'
ALL = ROOT / 'results/all_peaks_motifs_20261108'
TEMPLATES = ROOT / 'manuscript/source/motif_tables'
FIG5 = {
    'Atf2(bZIP)/3T3L1-Atf2-ChIP-Seq(GSE56872)/Homer',
    'Fos(bZIP)/TSC-Fos-ChIP-Seq(GSE110950)/Homer',
    'Jun-AP1(bZIP)/K562-cJun-ChIP-Seq(GSE31477)/Homer',
}


def read_tsv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checked_template(region, hashes):
    ref = TEMPLATES / f'{region} motifs.html'
    historical = REV / f'motifs/{region}_historical_knownResults.txt'
    all_peaks = ALL / f'homer/{region}'
    for path in (ref, historical):
        hashes[str(path.relative_to(ROOT))] = sha(path)
    original = {r['Motif Name']: r for r in read_tsv(historical)}
    peaks = {r['Motif Name']: (rank, r) for rank, r in enumerate(read_tsv(all_peaks/'knownResults.txt'), 1)}
    template = html.parse(str(ref))
    table = template.find('.//table')
    assert region in table.findtext('caption') and 'bZIP/AP-1' in table.findtext('caption')
    table.remove(table.find('caption'))
    headers = [c.text_content().strip() for c in table.findall('thead/tr/th')]
    assert headers == ['Rank', 'Motif Logo', 'Transcription Factor / Name', 'P-value',
                       'q-value (Benjamini)', '% of Targets', '% of Background']
    models = {}
    for i, tr in enumerate(table.findall('tbody/tr'), 1):
        rank, logo_cell, name, *stats = tr.findall('td')
        model = name.text_content().strip()
        assert model not in models and int(rank.text) == i
        old = original[model]
        assert [c.text.strip() for c in stats] == [old[k] for k in (
            'P-value', 'q-value (Benjamini)', '% of Target Sequences with Motif',
            '% of Background Sequences with Motif')]
        global_rank, result = peaks[model]
        logo = all_peaks / f'knownResults/known{global_rank}.logo.svg'
        matrix = all_peaks / f'knownResults/known{global_rank}.motif'
        identity = matrix.read_text().splitlines()[0].split('\t')
        assert identity[1] == model and identity[0][1:] == old['Consensus'] == result['Consensus']
        archived_svg = logo_cell.find('svg')
        current_svg = etree.parse(str(logo)).getroot()
        def geometry(svg):
            return (dict(svg.attrib), [(t.text, dict(t.attrib)) for t in svg.iter('text')])
        assert geometry(archived_svg) == geometry(current_svg), model
        for path in (logo, matrix):
            hashes[str(path.relative_to(ROOT))] = sha(path)
        models[model] = (i, tr, logo, matrix, result['Consensus'])
    assert len(models) == {'BLA': 11, 'PC': 14}[region] and FIG5 <= models.keys()
    return template, headers, models


def prepare(work, out):
    for folder in ('logos', 'individual_tables', 'source_tables', 'qa'):
        (out / folder).mkdir(parents=True, exist_ok=True)
    qc_file = REV / 'qc/motif_background_counts.tsv'
    qc = {(x['region'], x['gene_set'], x['background']): x for x in read_tsv(qc_file)}
    weights_file = ALL / 'tables/sequence_weight_QC.tsv'
    seq_counts = {(x['region'], x['group']): int(x['n_sequences']) for x in read_tsv(weights_file)}
    audited = [qc_file, weights_file, ROOT / 'manuscript/source/BMC 09172026 with figures.docx']
    hashes = {str(p.relative_to(ROOT)): sha(p) for p in audited}
    runs = [(r, 'all_peaks', 'genomic', ALL / f'homer/{r}') for r in ('BLA', 'PC')]
    runs += [(r, 'all_DEG_pseudobulk', b, REV / f'motifs/homer_10k/{r}_all_DEG_pseudobulk_{b}')
             for b in ('genomic', 'accessible') for r in ('BLA', 'PC')]
    records, tables = [], []
    for num, (region, gene_set, bg, run) in enumerate(runs, 1):
        template, headers, models = checked_template(region, hashes)
        public_region = 'pPC' if region == 'PC' else region
        source = run / 'knownResults.txt'
        relpath = str(source.relative_to(ROOT))
        hashes[relpath] = sha(source)
        rows = read_tsv(source)
        assert len(rows) == 1049
        if gene_set == 'all_peaks':
            n_input = n_target = seq_counts[region, '1']
            n_bg = seq_counts[region, '0']
            foreground = 'All peaks'
        else:
            q = qc[region, gene_set, bg]
            n_input, n_target, n_bg = (int(q[k]) for k in
                ('n_target_input', 'n_target_after_GC', 'n_background_after_GC'))
            foreground = 'All DEG-linked peaks'
        title = f'{public_region} / {foreground} / ' + ('Genomic controls' if bg == 'genomic' else 'Accessible-peak controls')
        table_id = f'T{num:02d}_{public_region}_{gene_set}_{bg}'
        selected = []
        thits = next(k for k in rows[0] if k.startswith('# of Target'))
        bhits = next(k for k in rows[0] if k.startswith('# of Background'))
        for rank, row in enumerate(rows, 1):
            name, p, q = (row[k] for k in ('Motif Name', 'P-value', 'q-value (Benjamini)'))
            assert re.fullmatch(r'\d+(?:\.\d+)?e[+-]?\d+', p) and 0 <= float(q) <= 1
            record = dict(table_id=table_id, region=public_region, gene_set=gene_set, background=bg,
                          rank=rank, motif=name, consensus=row['Consensus'], p_HOMER=p,
                          log_p_HOMER=float(row['Log P-value']), q_HOMER_reported=float(q),
                          target_hits=float(row[thits]), target_percent=float(row['% of Target Sequences with Motif'][:-1]),
                          background_hits_weighted=float(row[bhits]), background_percent=float(row['% of Background Sequences with Motif'][:-1]),
                          target_input=n_input, target_retained=n_target, background_retained=n_bg,
                          manuscript_model=name in FIG5, source=relpath)
            records.append(record)
            if name in models:
                reference_rank, _, logo, matrix, consensus = models[name]
                assert row['Consensus'] == consensus
                local_matrix = run / f'knownResults/known{rank}.motif'
                if local_matrix.exists():
                    assert local_matrix.read_text().splitlines()[1:] == matrix.read_text().splitlines()[1:]
                logo_id = hashlib.sha256((name + consensus).encode()).hexdigest()[:12]
                logo_rel = f'logos/{logo_id}.svg'
                (out / logo_rel).write_bytes(logo.read_bytes())
                selected.append(dict(record, source_row=len(records)+1, manuscript_list_rank=reference_rank,
                                     q_display='<0.00005' if float(q) == 0 else q, logo=logo_rel,
                                     logo_source=str(logo.relative_to(ROOT))))
        assert len(selected) == len(models) and {r['motif'] for r in selected} == models.keys()
        selected.sort(key=lambda r: (r['q_HOMER_reported'], r['rank']))
        body = template.find('.//tbody')
        for display_rank, row in enumerate(selected, 1):
            row['display_rank'] = display_rank
            tr = models[row['motif']][1]
            cells = tr.findall('td')
            cells[0].text = str(display_rank)
            for c, value in zip(cells[3:], (row['p_HOMER'], row['q_display'],
                    f"{row['target_percent']:.2f}%", f"{row['background_percent']:.2f}%")):
                c.text = value
            body.append(tr)  # Reorder the manuscript's own rows, including their original SVGs.
        template.find('.//title').text = title
        (work / f'{table_id}.html').write_bytes(etree.tostring(template, encoding='utf-8', method='html', doctype='<!DOCTYPE html>'))
        tables.append(dict(id=table_id, title=title, headers=headers, rows=selected))
    assert len(records) == 6294 and sum(len(t['rows']) for t in tables) == 75
    for filename, entries in [('all_motifs.tsv', records), ('selected_motifs.tsv', [r for t in tables for r in t['rows']])]:
        with (out / 'source_tables' / filename).open('w', newline='') as stream:
            writer = csv.DictWriter(stream, delimiter='\t', fieldnames=list(entries[0]))
            writer.writeheader()
            writer.writerows(entries)
    (work / 'table_data.json').write_text(json.dumps(dict(output_dir=str(out), tables=tables, records=records)))
    (out / 'qa/source_hashes.json').write_text(json.dumps(hashes, indent=2) + '\n')
    print('Matched 11 BLA and 14 pPC manuscript rows to their original and current HOMER records.')


def pdf(work, out):
    from pypdf import PdfReader, PdfWriter
    poppler = shutil.which('pdftoppm') or str(Path.home() / '.cache/codex-runtimes/codex-primary-runtime/dependencies/native/poppler/bin/pdftoppm')
    data = json.loads((work / 'table_data.json').read_text())
    assert Path(data['output_dir']) == out
    writer = PdfWriter()
    for i, t in enumerate(data['tables'], 1):
        stem = out / 'individual_tables' / t['id']
        individual = stem.with_suffix('.pdf')
        single = PdfReader(individual)
        assert len(single.pages) == 1 and single.metadata.title == t['title']
        page_text = single.pages[0].extract_text()
        assert 'Selected Motif Enrichment Results' not in page_text and t['title'] not in page_text
        compact = re.sub(r'\s+', '', page_text)
        positions = []
        for row in t['rows']:
            record = row['motif'] + row['p_HOMER'] + row['q_display'] + f"{row['target_percent']:.2f}%{row['background_percent']:.2f}%"
            positions.append(compact.index(record))
        assert positions == sorted(positions)
        writer.append(single, outline_item=t['title'])
        writer.set_page_label(i-1, i-1, prefix=t['title'])
        for dpi, prefix in [(300, stem), (125, out/'qa'/f'pdf_page-{i}')]:
            subprocess.run([poppler, '-singlefile', '-r', str(dpi), '-png', str(individual), str(prefix)],
                           check=True, capture_output=True)
    writer.page_mode = '/UseOutlines'
    writer.add_metadata({'/Title': 'Manuscript motif enrichment tables for BLA and pPC'})
    writer.compress_identical_objects()
    writer.write(out / 'HOMER_motif_tables.pdf')
    reader = PdfReader(out / 'HOMER_motif_tables.pdf')
    assert len(reader.pages) == 6 and reader.page_labels == [t['title'] for t in data['tables']]
    print('Saved six caption-free tables, individual PNGs and a bookmarked PDF.')


def verify(work, out):
    """Read back the published cells, image relationships and PDF text after export."""
    from pypdf import PdfReader
    from PIL import Image
    data = json.loads((work/'table_data.json').read_text())
    hashes = json.loads((out/'qa/source_hashes.json').read_text())
    assert all(sha(ROOT/p) == digest for p, digest in hashes.items())
    full = read_tsv(out/'source_tables/all_motifs.tsv')
    assert len(full) == 6294 and len(read_tsv(out/'source_tables/selected_motifs.tsv')) == 75
    pdf_book = PdfReader(out/'HOMER_motif_tables.pdf')
    assert [bookmark.title for bookmark in pdf_book.outline] == [t['title'] for t in data['tables']]
    unpower = str.maketrans('⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹', '-+0123456789')
    with ZipFile(out/'HOMER_motif_tables.xlsx') as archive:
        def xml(member):
            return etree.fromstring(archive.read(member))
        strings = [''.join(si.itertext()) for si in xml('xl/sharedStrings.xml')]
        def cells(sheet):
            answer = {}
            for c in xml(f'xl/worksheets/sheet{sheet}.xml').iterfind('.//{*}c'):
                value = c.findtext('{*}v')
                if value is not None:
                    assert c.get('t') != 'e'
                    answer[c.get('r')] = strings[int(value)] if c.get('t') == 's' else value
            return answer
        source_cells = cells(7)
        assert len(xml('xl/workbook.xml').find('{*}sheets')) == 7
        for i, table in enumerate(data['tables'], 1):
            records = table['rows']
            raw = read_tsv(ROOT/records[0]['source'])
            indexed = {r['motif']: r for r in records}
            visible = sorted(((rank, row) for rank, row in enumerate(raw, 1) if row['Motif Name'] in indexed),
                             key=lambda item: (float(item[1]['q-value (Benjamini)']), item[0]))
            assert [r['Motif Name'] for _, r in visible] == [r['motif'] for r in records]
            sheet = cells(i)
            assert [sheet[col+'1'] for col in 'ABCDEFG'] == table['headers']
            assert len(sheet) == 7 + 6 * len(records)
            drawing = xml(f'xl/drawings/drawing{i}.xml')
            assert len(drawing) == len(records)
            links = {r.get('Id'): r.get('Target').lstrip('/') for r in xml(f'xl/drawings/_rels/drawing{i}.xml.rels')}
            for rank, row in enumerate(raw, 1):
                n = (i-1)*1049 + rank + 1
                exported = full[n-2]
                name, p, q = (row[k] for k in ('Motif Name', 'P-value', 'q-value (Benjamini)'))
                assert source_cells[f'F{n}'] == exported['motif'] == name
                assert source_cells[f'G{n}'] == exported['consensus'] == row['Consensus']
                assert source_cells[f'H{n}'].replace(' × 10', 'e').translate(unpower) == exported['p_HOMER'] == p
                assert float(source_cells[f'J{n}']) == float(q) == float(exported['q_HOMER_reported'])
                for col, field, key in [('L', 'target_percent', '% of Target Sequences with Motif'),
                                        ('N', 'background_percent', '% of Background Sequences with Motif')]:
                    assert math.isclose(float(source_cells[f'{col}{n}'])*100, float(row[key][:-1]), abs_tol=1e-12)
                    assert float(exported[field]) == float(row[key][:-1])
            compact = re.sub(r'\s+', '', pdf_book.pages[i-1].extract_text())
            last = -1
            for j, ((rank, raw_row), row) in enumerate(zip(visible, records), 1):
                n = j+1
                assert int(sheet[f'A{n}']) == row['display_rank'] == j and row['rank'] == rank
                assert sheet[f'C{n}'].replace('\n', '') == raw_row['Motif Name']
                assert sheet[f'D{n}'].replace(' × 10', 'e').translate(unpower) == raw_row['P-value']
                assert float(sheet[f'E{n}']) == float(raw_row['q-value (Benjamini)'])
                for col, field in [('F', 'target_percent'), ('G', 'background_percent')]:
                    assert math.isclose(float(sheet[f'{col}{n}'])*100, row[field], abs_tol=1e-12)
                anchor = drawing[j-1]
                assert int(anchor.findtext('{*}from/{*}row')) == j and anchor.findtext('{*}from/{*}col') == '1'
                image_id = anchor.find('.//{*}blip').get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}embed')
                assert archive.read(links[image_id]) == (out/row['logo']).with_suffix('.png').read_bytes()
                sig = row['motif'] + row['p_HOMER'] + row['q_display'] + f"{row['target_percent']:.2f}%{row['background_percent']:.2f}%"
                last = compact.index(sig, last+1)
            with Image.open(out/'individual_tables'/(table['id']+'.png')) as png:
                assert all(abs(dpi-300) < 1 for dpi in png.info['dpi'])
    qa = out/'qa'
    assert '0 entries' in (qa/'workbook_formula_check.txt').read_text()
    verification = dict(checked_utc=datetime.now(timezone.utc).isoformat(), source_hashes_verified=len(hashes),
                        manuscript_models=dict(BLA=11, pPC=14), comparisons=6, full_rows_checked=len(full),
                        displayed_rows_checked=75, matched_workbook_logo_anchors=75, combined_pdf_pages=6,
                        full_database_size_per_run=1049, individual_png_dpi=300, displayed_order='HOMER q ascending, then original HOMER rank',
                        table_captions=0, formula_errors=0, reran_HOMER=False)
    (qa/'verification.json').write_text(json.dumps(verification, indent=2)+'\n')
    manifest_path = out/'artifact_manifest.json'
    files = [p for p in sorted(out.rglob('*')) if p.is_file() and p != manifest_path and p.name != '.DS_Store']
    builders = [Path(__file__).resolve(), ROOT/'scripts/build_homer_style_workbook.mjs']
    manifest = dict(created_utc=verification['checked_utc'], builders={str(p.relative_to(ROOT)):sha(p) for p in builders},
                    files=[dict(path=str(p.relative_to(out)), bytes=p.stat().st_size, sha256=sha(p)) for p in files])
    manifest_path.write_text(json.dumps(manifest, indent=2)+'\n')
    print(f"Verified 75 illustrated rows and logos, {len(full):,} full results and {len(files)} package files.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    phases = {'prepare': prepare, 'pdf': pdf, 'verify': verify}
    parser.add_argument('phase', choices=phases)
    parser.add_argument('work_dir', type=Path)
    parser.add_argument('--output-dir', type=Path, default=OUT)
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    phases[args.phase](args.work_dir.resolve(), args.output_dir.resolve())
