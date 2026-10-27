#!/usr/bin/env python3
"""Build auditable Table S2 from curated annotations and local sequence outputs.
Core outputs require only Python's standard library. Optional XLSX uses openpyxl.
No online queries, germline reassignment, SHM inference, or new IMGT numbering.
"""
import argparse, csv, hashlib, io, json, re, textwrap, zipfile
from collections import defaultdict
from pathlib import Path
import xml.etree.ElementTree as ET
W = '{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
AA3 = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(), 'ARNDCQEGHILKMFPSTWYV'))


def cell_text(cell):
    paragraphs=[]
    for p in cell.findall('./'+W+'p'):
        bits=[]
        for e in p.iter():
            tag=e.tag.removeprefix(W)
            if tag=='t': bits.append(e.text or '')
            elif tag in ('br','cr'): bits.append('\n')
            elif tag=='tab': bits.append(' ')
            elif tag=='sym':
                code=e.get(W+'char',''); font=e.get(W+'font','')
                if font.lower()=='wingdings' and code.upper() in ('F0E0','00E0'):
                    bits.append('-->')
                else: raise ValueError('Unrecognized Word symbol: '+font+' '+code)
        paragraphs.append(''.join(bits))
    return '\n'.join(paragraphs).strip().replace('\uf0e0','-->').replace('→','-->')


def read_table2_docx(path):
    with zipfile.ZipFile(path) as z: root=ET.fromstring(z.read('word/document.xml'))
    for table in root.iter(W+'tbl'):
        cells=[[cell_text(c) for c in r.findall(W+'tc')] for r in table.findall(W+'tr')]
        if not cells or not any('UNII' in x for x in cells[0]): continue
        rows=[]
        for values in cells[1:]:
            if len(values)!=8: raise ValueError('Expected eight Table 2 columns')
            no,name,uniis,germline,motif,site,status,remarks=values
            if not no.isdigit(): continue
            parts=name.splitlines()
            ids=re.findall(r'\b[A-Z0-9]{10}\b',uniis)
            m=re.search(r'(VH|VL)\s*(\d+[A-Z]?)',site)
            if not ids or not m: raise ValueError('Cannot parse Table 2 row '+no)
            rows.append(dict(table2_no=int(no),antibody=parts[0],target=' '.join(parts[1:]),
                gsrs_uniis=';'.join(ids),germline_and_antibody_origin=germline,
                cys_segment=re.sub(r'\s+','',motif),domain=m[1],cys_imgt=m[2],
                region=' '.join(site.splitlines()[1:]),clinical_status=status,origin_remarks=remarks))
        if [r['table2_no'] for r in rows]!=list(range(1,len(rows)+1)):
            raise ValueError('Table 2 numbering is not consecutive')
        if len(rows)!=22: raise ValueError('Expected finalized 22-row Table 2; found '+str(len(rows)))
        return rows
    raise ValueError('No Table 2 found in Word document')


ANNOTATION_FIELDS = [
    'table2_no', 'antibody', 'target', 'gsrs_uniis',
    'germline_and_antibody_origin', 'cys_segment', 'domain', 'cys_imgt',
    'region', 'clinical_status', 'origin_remarks',
]


def read_table2(path):
    """Read portable curated annotations; retain support for the original DOCX."""
    if path.suffix.lower() == '.docx':
        return read_table2_docx(path)
    if path.suffix.lower() != '.tsv':
        raise ValueError('Annotation input must be a TSV or DOCX file')
    with path.open(newline='', encoding='utf-8-sig') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        missing = set(ANNOTATION_FIELDS) - set(reader.fieldnames or [])
        if missing:
            raise ValueError('Missing annotation columns: ' + ', '.join(sorted(missing)))
        rows = []
        seen_uniis = set()
        for line_no, source in enumerate(reader, 2):
            if None in source or any(source.get(k) is None for k in ANNOTATION_FIELDS):
                raise ValueError(f'Malformed annotation TSV record at line {line_no}')
            row = {k: source[k] for k in ANNOTATION_FIELDS}
            try:
                row['table2_no'] = int(row['table2_no'])
            except ValueError as error:
                raise ValueError(f'Invalid annotation row number at line {line_no}') from error
            if not row['antibody'].strip() or row['domain'] not in ('VH', 'VL'):
                raise ValueError(f'Invalid antibody/domain at line {line_no}')
            if not re.fullmatch(r'\d+[A-Z]?', row['cys_imgt']):
                raise ValueError(f'Invalid IMGT site at line {line_no}')
            if not row['cys_segment'] or set(row['cys_segment']) - set(AA3.values()):
                raise ValueError(f'Invalid cysteine-containing segment at line {line_no}')
            for unii in row['gsrs_uniis'].split(';'):
                if not re.fullmatch(r'[A-Z0-9]{10}', unii) or unii in seen_uniis:
                    raise ValueError(f'Invalid or duplicate UNII at line {line_no}: {unii}')
                seen_uniis.add(unii)
            rows.append(row)
    if len(rows) != 22 or [r['table2_no'] for r in rows] != list(range(1, 23)):
        raise ValueError('Expected 22 consecutively numbered curated annotation rows')
    return rows


class Inputs:
    def __init__(self, path):
        self.path=Path(path); self.z=zipfile.ZipFile(path) if self.path.is_file() else None
        self.members={Path(n).name:n for n in self.z.namelist() if not n.endswith('/')} if self.z else {}
    def read(self,name):
        return self.z.read(self.members[name]) if self.z else (self.path/name).read_bytes()


def tsv(data): return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')),delimiter='\t'))


def fasta(data):
    header=None; seq=[]
    for line in data.decode().splitlines():
        line=line.strip()
        if line.startswith('>'):
            if header is not None: yield header,''.join(seq)
            header=line[1:];seq=[]
        elif line: seq.append(line.upper())
    if header is not None: yield header,''.join(seq)


def write_tsv(path,rows,fields=None):
    fields=fields or list(rows[0])
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--table2',required=True,type=Path,help='Curated Table2_annotations.tsv (or original 22-row DOCX)')
    ap.add_argument('--inputs',required=True,type=Path,help='TableS2_inputs.zip or extracted directory')
    ap.add_argument('--out',type=Path,default=Path('TableS2_results'))
    ap.add_argument('--xlsx',action='store_true',help='Also create XLSX; requires openpyxl')
    a=ap.parse_args(); table=read_table2(a.table2); inp=Inputs(a.inputs)
    out=a.out
    if out.exists() and any(out.iterdir()):
        ap.error('Output directory is not empty; choose a new --out directory to preserve earlier results')
    out.mkdir(parents=True,exist_ok=True)
    names=['gsrs_mabs_20260806.jsonl','gsrs_single_cys_imgt_20260806.tsv',
           'table23_single_cys_domains.tsv','table23_single_cys_domains.fasta','2HWZ.pdb']
    data={n:inp.read(n) for n in names}
    checksums=[dict(file=n,sha256=hashlib.sha256(b).hexdigest()) for n,b in data.items()]
    checksums.append(dict(file=str(a.table2),sha256=hashlib.sha256(a.table2.read_bytes()).hexdigest()))
    wanted={u for r in table for u in r['gsrs_uniis'].split(';')}
    records={}
    for line_no,line in enumerate(data[names[0]].decode('utf-8-sig').splitlines(),1):
        if not line.strip(): continue
        try:r=json.loads(line)
        except json.JSONDecodeError as e: raise ValueError(f'Invalid JSON at line {line_no}: {e}')
        u=r.get('approvalID','')
        if u in wanted:
            if u in records: raise ValueError('Duplicate GSRS record for '+u)
            records[u]=r
    ann={r['unii']:r for r in tsv(data[names[1]])}
    metadata={r['unii']:r for r in tsv(data[names[2]])}
    domains={}
    for header,seq in fasta(data[names[3]]):
        m=re.search(r'UNII=([A-Z0-9]{10})\|(VH|VL)\|extra_Cys_IMGT=([^|]+)',header)
        if not m: raise ValueError('Unexpected FASTA header: '+header)
        u,domain,pos=m.groups()
        if u in domains: raise ValueError('Duplicate domain FASTA record for '+u)
        domains[u]=dict(sequence=seq,domain=domain,cys_imgt=pos)
    # SEQRES retains deposited full chain sequence; ATOM coordinates can omit residues.
    pdb_sequences=defaultdict(list)
    for line in data['2HWZ.pdb'].decode().splitlines():
        if line.startswith('SEQRES'):
            pdb_sequences[line[11]].extend(AA3.get(x,'X') for x in line[19:70].split())
    pdb_sequences={k:''.join(v) for k,v in pdb_sequences.items()}
    domain_rows=[]; subunit_rows=[]; review=[]; fasta_rows=[]
    for row in table:
        per_record=[]
        for u in row['gsrs_uniis'].split(';'):
            if u not in domains or u not in metadata: raise ValueError('Missing extracted domain: '+u)
            ds=domains[u];meta=metadata[u];seq=ds['sequence'];annotation=ann.get(u,{})
            if (ds['domain'],ds['cys_imgt'])!=(row['domain'],row['cys_imgt']):
                raise ValueError('Table 2/FASTA position mismatch: '+u)
            if (meta['domain'],meta['extra_cys_imgt'])!=(ds['domain'],ds['cys_imgt']):
                raise ValueError('Domain TSV/FASTA mismatch: '+u)
            if len(seq)!=int(meta['domain_length']): raise ValueError('Domain length mismatch: '+u)
            if set(seq)-set(AA3.values()): raise ValueError('Nonstandard domain amino acids: '+u)
            cys=[i+1 for i,x in enumerate(seq) if x=='C']
            if len(cys)!=3: raise ValueError('Expected three Cys in selected single-extra-Cys domain: '+u)
            # Use previously established C23/C104 and one-extra-Cys annotations, not new numbering.
            extra_index=cys[1] if int(re.match(r'\d+',row['cys_imgt'])[0])<104 else cys[2]
            motif=row['cys_segment']
            matches=[m.start() for m in re.finditer('(?='+re.escape(motif)+')',seq)]
            if not any(start<=extra_index-1<start+len(motif) for start in matches):
                raise ValueError('Table 2 motif does not span annotated extra Cys: '+u)
            record=records.get(u); uuid=record.get('uuid','') if record else ''
            matched=[];subunits=(record or {}).get('protein',{}).get('subunits',[])
            for sub in subunits:
                full=re.sub(r'\s+','',sub.get('sequence','')).upper(); idx=sub.get('subunitIndex','')
                if seq in full:matched.append(str(idx))
                subunit_rows.append(dict(table2_no=row['table2_no'],antibody=row['antibody'],unii=u,
                    gsrs_uuid=uuid,subunit_index=idx,sequence_length=len(full),sequence=full,
                    contains_selected_domain='YES' if seq in full else 'NO'))
            if u=='DQ448MW7KS':
                chains=[k for k,v in pdb_sequences.items() if seq in v]
                if not chains: raise ValueError('Palivizumab domain not found in 2HWZ SEQRES')
                verified_source='PDB 2HWZ SEQRES chain(s) '+','.join(chains)
                review.append(dict(table2_no=row['table2_no'],antibody=row['antibody'],unii=u,
                    item='SEQUENCE_SOURCE',detail='PDB 2HWZ sequence; GSRS protein record absent from supplied protein-only extract.'))
            else:
                if not record or not matched: raise ValueError('Domain not found in GSRS subunits: '+u)
                verified_source='GSRS snapshot 2026-08-06; subunit(s) '+','.join(matched)
                key='vh_extra_positions' if row['domain']=='VH' else 'vl_extra_positions'
                if annotation.get(key) and row['cys_imgt'] not in [x.split(':')[0] for x in annotation[key].split(';')]:
                    raise ValueError('Original IMGT output disagrees with target position: '+u)
            if annotation.get('qc_notes'):
                review.append(dict(table2_no=row['table2_no'],antibody=row['antibody'],unii=u,
                    item='ORIGINAL_QC_NOTE',detail=annotation['qc_notes']))
            dr=dict(table2_no=row['table2_no'],antibody=row['antibody'],unii=u,gsrs_uuid=uuid,
                gsrs_url='https://gsrs.ncats.nih.gov/ginas/app/ui/substances/'+uuid if uuid else 'https://gsrs.ncats.nih.gov/ginas/app/beta/substances/'+u,
                domain=row['domain'],cys_imgt=row['cys_imgt'],region=row['region'],
                selected_domain_length=len(seq),selected_domain_sequence=seq,
                extra_cys_sequence_index=extra_index,all_cys_sequence_indices=';'.join(map(str,cys)),
                cys_segment=motif,sequence_source=verified_source,
                screen_valid_pair=annotation.get('valid_pair',''),
                total_extra_cys_across_numbered_domains=annotation.get('total_extra_cys',''),
                vh_extra_positions=annotation.get('vh_extra_positions',''),
                vl_extra_positions=annotation.get('vl_extra_positions',''))
            domain_rows.append(dr);per_record.append(dr)
            fasta_rows.append((f"Table2_{row['table2_no']}|{row['antibody'].replace(' ','_')}|UNII={u}|{row['domain']}|extra_Cys_IMGT={row['cys_imgt']}",seq))
        if len({r['selected_domain_sequence'] for r in per_record})!=1:
            raise ValueError('Grouped Table 2 records have different selected domain sequences: '+row['antibody'])
        ref=per_record[0]
        row.update(selected_domain_sequence=ref['selected_domain_sequence'],selected_domain_length=ref['selected_domain_length'],
            extra_cys_sequence_index=ref['extra_cys_sequence_index'],
            gsrs_uuids=';'.join(r['gsrs_uuid'] for r in per_record if r['gsrs_uuid']),
            sequence_sources='; '.join(r['sequence_source'] for r in per_record),
            vh_extra_positions=ref['vh_extra_positions'],vl_extra_positions=ref['vl_extra_positions'],
            total_extra_cys_across_numbered_domains=ref['total_extra_cys_across_numbered_domains'])
    write_tsv(out/'TableS2.tsv',table)
    write_tsv(out/'TableS2_domains.tsv',domain_rows)
    write_tsv(out/'TableS2_GSRS_subunits.tsv',subunit_rows)
    write_tsv(out/'TableS2_review.tsv',review,fields=['table2_no','antibody','unii','item','detail'])
    write_tsv(out/'input_checksums.tsv',checksums)
    with open(out/'TableS2_single_cys_domains.fasta','w') as f:
        for h,s in fasta_rows:f.write('>'+h+'\n'+'\n'.join(textwrap.wrap(s,80))+'\n')
    metadata_note={
        'table2_entries':len(table),'selected_domain_records':len(domain_rows),
        'gsrs_records_found':len(records),'source_snapshot':'2026-08-06',
        'annotation_policy':'Table 2 germline and origin text copied verbatim, not inferred or reassigned.',
        'numbering_policy':'IMGT positions reused from supplied extraction outputs; no new ANARCI run.',
        'sequence_index_policy':'1-based position within selected domain sequence; distinct from IMGT numbering.',
        'subunit_policy':'Full deposited GSRS subunits, including constant regions/fusion sequences. They are not labeled as isolated VH/VL domains.',
        'screen_policy':'All extra-Cys positions copied from original screen; no disulfide pairing inferred.',
        'palivizumab_policy':'Selected VL validated against PDB 2HWZ SEQRES. Absence from protein-only extract is not absence of a GSRS UNII record.',
        'germline_alignment_policy':'No raw germline alignments were supplied; curated assignments retained without claiming independent origin verification.'}
    (out/'provenance.json').write_text(json.dumps(metadata_note,indent=2)+'\n')
    (out/'README.txt').write_text('Supplementary Table S2\n\n'+
        'TableS2.tsv: 22 manuscript entries; both Tositumomab UNIIs grouped.\n'+
        'TableS2_domains.tsv and FASTA: 23 Cys-bearing variable-domain records.\n'+
        'TableS2_GSRS_subunits.tsv: full GSRS subunit sequences, not trimmed VH/VL domains.\n'+
        'TableS2_review.tsv: retained source/QC notes, not automatically excluded entries.\n'+
        'input_checksums.tsv and provenance.json: input identity and analysis rules.\n\n'+
        'The supplied FASTA contains the Cys-bearing domain only, not every cognate domain.\n'+
        'Germline assignments and SHM/junctional interpretations are copied from finalized Table 2.\n'+
        'Raw germline alignment evidence can be linked separately when assembling the final supplement.\n')
    if a.xlsx:
        try:from openpyxl import Workbook
        except ImportError:raise SystemExit('TSV/FASTA outputs complete. XLSX needs: python -m pip install openpyxl')
        from openpyxl.styles import Font,PatternFill,Alignment
        from openpyxl.utils import get_column_letter
        wb=Workbook();wb.remove(wb.active)
        for title,rs in [('Table S2',table),('Domains',domain_rows),('GSRS subunits',subunit_rows),('Review',review),('Checksums',checksums)]:
            ws=wb.create_sheet(title); fields=list(rs[0]) if rs else ['item','detail'];ws.append(fields)
            for rr in rs:ws.append([rr.get(k,'') for k in fields])
            ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
            for c in ws[1]:c.font=Font(bold=True);c.fill=PatternFill('solid',fgColor='E9EFF5')
            for i,key in enumerate(fields,1):ws.column_dimensions[get_column_letter(i)].width=65 if ('sequence' in key or 'remarks' in key) else 25
            for row_cells in ws.iter_rows(min_row=2):
                for c in row_cells:c.alignment=Alignment(vertical='top',wrap_text=True)
        wb.save(out/'TableS2.xlsx')
    print(f'PASS: {len(table)} Table 2 entries; {len(domain_rows)} domain records; {len(records)} GSRS records.')
    print('PASS: selected domains match GSRS subunits or PDB 2HWZ; motifs span annotated Cys.')
    print('Output:',out.resolve())

if __name__=='__main__':main()
