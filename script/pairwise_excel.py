"""Memory-bounded Excel export from the aggregated CSV; preserve numeric types."""
import csv
import math
from pathlib import Path

def export_excel(src,dst):
    import xlsxwriter
    Path(dst).parent.mkdir(parents=True,exist_ok=True)
    with open(src,newline="",encoding="utf-8") as f, xlsxwriter.Workbook(str(dst),{
        "constant_memory":True,"strings_to_formulas":False,"strings_to_urls":False}) as w:
        reader=csv.reader(f); header=next(reader)
        if len(header)>16384: raise ValueError("Excel column limit exceeded")
        ws=w.add_worksheet("pairwise")
        fmt=w.add_format({"bold":True,"bg_color":"#DCE6F1","text_wrap":True})
        ws.write_row(0,0,header,fmt)
        ws.freeze_panes(1,3); ws.set_column(0,2,22); ws.set_column(3,len(header)-1,18)
        i=0
        for i,row in enumerate(reader,1):
            if i>=1048576: raise ValueError("Excel row limit exceeded")
            if len(row)!=len(header): raise ValueError("Malformed CSV row")
            for j,v in enumerate(row):
                if not v: continue
                if j<3 or header[j].endswith("__status") or header[j].endswith("__filter_pass"):
                    ws.write_string(i,j,v)
                else:
                    number=float(v)
                    if math.isfinite(number): ws.write_number(i,j,number)
                    else: ws.write_string(i,j,v)
        ws.autofilter(0,0,i,len(header)-1)

if "snakemake" in globals():
    export_excel(snakemake.input[0],snakemake.output[0])
