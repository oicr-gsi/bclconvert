import argparse
import json
import re
import sys
import xml.etree.ElementTree as ET

parser = argparse.ArgumentParser(description='Compose a samplesheet given sample metadata.')
parser.add_argument('-i', '--input', help="Input json file with sample metadata", default="0")
parser.add_argument('-m', '--mask', help="Base Mask", required=False)
parser.add_argument('-l', '--lanes', help="Lanes", required=False)
parser.add_argument('-r', '--runinfo', help="RunInfo.xml, used to expand '*' in the mask", required=False)
args = parser.parse_args()


def read_cycles(runinfo):
    '''Number of cycles for each read, in run order, from RunInfo.xml'''
    reads = ET.parse(runinfo).getroot().findall('./Run/Reads/Read')
    reads.sort(key=lambda r: int(r.get('Number')))
    return [int(r.get('NumCycles')) for r in reads]


def expand_mask(mask, runinfo):
    '''
       Replace '*' in each mask segment with the cycles left over for that read,
       e.g. I8N* on a 10-cycle index read becomes I8N2 (BCL Convert does not accept '*')
    '''
    segments = mask.split(";")
    if "*" not in mask:
        return mask
    if not runinfo:
        sys.exit(f"Mask {mask} uses '*', which BCL Convert does not accept; RunInfo.xml is needed to expand it")
    cycles = read_cycles(runinfo)
    if len(segments) != len(cycles):
        sys.exit(f"Mask {mask} has {len(segments)} segments but RunInfo.xml lists {len(cycles)} reads")
    expanded = []
    for segment, total in zip(segments, cycles):
        parts = re.findall(r'([YINU])(\d+|\*)', segment)
        if "".join(t + n for t, n in parts) != segment or [n for _, n in parts].count("*") > 1:
            sys.exit(f"Cannot parse mask segment {segment}")
        explicit = sum(int(n) for _, n in parts if n != "*")
        left = total - explicit
        if "*" in segment and left < 0:
            sys.exit(f"Mask segment {segment} asks for {explicit} cycles but the read has only {total}")
        out = "".join(t + (str(left) if n == "*" else n) for t, n in parts if not (n == "*" and left == 0))
        expanded.append(out)
    return ";".join(expanded)


'''
   Handle both types of barcodes, dual or single
'''
lanes = []
haveLanes = ""

with open("samplesheet.csv", "w") as ss:
    ss.write("[Data]\n")
    ss_lines = []
    lanes = re.split(",", args.lanes) if args.lanes else []
    ss_fields = 0
    dualBarcodes = False

    with open(args.input) as js:
        sample = json.load(js)
        print(sample)
        name = sample['name']
        barcodes = sample['barcodes']
        for barcode in barcodes:
            try:
                (bc1, bc2) = barcode.split("-")
                ss_lines.append(f'{name},{bc1},{bc2}\n')
                dualBarcodes = True
            except:
                ss_lines.append(f'{name},{barcode}\n')

    if lanes and len(lanes) > 0:
        haveLanes = "Lane,"
        ss_fields += 1
    if dualBarcodes:
        ss.write(haveLanes + "Sample_ID,index,index2\n")
        ss_fields += 3
    else:
        ss.write(haveLanes + "Sample_ID,index\n")
        ss_fields += 2

    if lanes and len(lanes) > 0:
        for lane in lanes:
            for line in ss_lines:
                out_line = ",".join([lane, line])
                ss.write(out_line)
    else:
        for line in ss_lines:
            ss.write(line)

    # Accept bcl2fastq-style masks (e.g. y151,i8n*,i8n*,y151) as well as
    # BCL Convert style (Y151;I8N*;I8N*;Y151): uppercase and use ';' separators
    mask = args.mask.strip().upper().replace(",", ";") if args.mask else ""
    if mask and re.match(r'^[YINU0-9*]+(;[YINU0-9*]+)*$', mask):
        mask = expand_mask(mask, args.runinfo)
        print(f'We have a valid mask {mask}')
        mask_line = ",".join(["OverrideCycles", mask])
        for i in range(0, ss_fields - 2):
            mask_line += ","
        ss.write("\n\n[Settings]\n")
        ss.write(mask_line + "\n")
    ss.close()
