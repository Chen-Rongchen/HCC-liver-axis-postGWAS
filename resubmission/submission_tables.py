"""Format the journal workbook and derive the group sizes for each regression contrast."""
from pathlib import Path
from io import BytesIO
from zipfile import ZipFile, ZIP_DEFLATED
from copy import copy
import csv, re
from openpyxl import load_workbook
from openpyxl.styles import Alignment
from openpyxl.utils import get_column_letter

derived = Path(__file__).resolve().parents[1] / 'derived'

def group_counts():
    # Follow model_engine.py and use ancestry-specific outcomes and block availability.
    counts = {}
    for branch in ('boundary', 'neutral'):
        with (derived / (branch + '_analysis_source.tsv')).open() as f:
            rows = [r for r in csv.DictReader(f, delimiter='\t')
                    if r['seed_gene']=='False' and r['complete_X']=='True']
        for a in ('EUR','EAS'):
            sample = [r for r in rows if r[a+'_Y'] and r[a+'_ld_block']]
            counts[branch,a] = len(sample), sum(int(r['B']) >= 4 for r in sample), sum(int(r['B']) >= 1 for r in sample)
    return counts

def publish(source, dest):
    wb = load_workbook(source)
    s1 = wb['S1']
    for row in s1.iter_rows(min_row=2):
        if row[0].value=='AST':
            row[13].value=row[13].value.replace('5 October 2026','5 Oct 2026')
        if row[0].value=='NAFLD':
            row[3].value=row[3].value.replace('nonalcoholic','non-alcoholic')

    s3 = wb['S3']
    s3.delete_cols(7)
    s3.delete_cols(5)
    s3.column_dimensions['E'].width=18
    s3.column_dimensions['C'].width=57
    for row in s3.iter_rows(min_row=2):
        if row[0].value=='1000G_EUR':
            row[2].value='Reference genotypes for pairwise r² among minimum-P variants (23 unique pairs)'
        for c in row[2:4]:
            c.alignment=Alignment(wrap_text=True,vertical='center')
        s3.row_dimensions[row[0].row].height=51

    # Retain the parameter names and their implemented values.
    s4 = wb['S4']
    s4.delete_cols(4,4)
    s4.delete_cols(1)
    s4.column_dimensions['A'].width=29
    s4.column_dimensions['B'].width=87
    for c, in s4.iter_rows(min_row=2,min_col=2,max_col=2):
        c.alignment=Alignment(wrap_text=True,vertical='center')
        s4.row_dimensions[c.row].height=33

    s6 = wb['S6']
    counts = group_counts()
    # The original high_n counts B >= 4 even when the fitted contrast is B >= 1 vs B = 0.
    widths=[s6.column_dimensions[c.column_letter].width for c in s6[1]]
    s6['F1']='n_B_ge_4'
    s6.insert_cols(6,3)
    widths[5]=15
    widths[5:5]=[26,18,19]
    for j,width in enumerate(widths,1):
        s6.column_dimensions[get_column_letter(j)].width=width
    for i,row in enumerate(s6.rows,1):
        if i==1:
            values=('contrast','first_group_n','second_group_n')
        else:
            branch,a,scope,model,n=(c.value for c in row[:5])
            high=row[8].value
            if scope=='overall':
                total,high_check,first=counts[branch,a]
                assert (total,high_check)==(n,high)
                label='B ≥ 1 vs B = 0'
                row[-1].value='overall_association_not_selection_adjusted'
            else:
                first=high
                label='B = 4–6 vs B = 1–3' if scope=='exclude_B7plus' else 'B ≥ 4 vs B = 1–3'
            values=(label,first,n-first)
        for c,v in zip(row[5:8],values):
            c.value=v
            c._style=copy(row[4]._style)

    s20 = wb['S20']
    s20.delete_cols(11)
    s20.column_dimensions['K'].width=32
    for sh in (s3,s4,s6,s20):
        sh.auto_filter.ref=sh.dimensions
    # Normalize metadata and ZIP timestamps to make the workbook deterministic.
    buf=BytesIO()
    wb.save(buf)
    with ZipFile(buf) as src, ZipFile(dest,'w',ZIP_DEFLATED) as out:
        for item in src.infolist():
            data=src.read(item)
            if item.filename=='docProps/core.xml':
                data=re.sub(rb'(<dcterms:modified[^>]*>).*?(</dcterms:modified>)',rb'\g<1>2026-12-19T00:00:00Z\2',data)
            item.date_time=(2026,12,19,0,0,0)
            out.writestr(item,data)
