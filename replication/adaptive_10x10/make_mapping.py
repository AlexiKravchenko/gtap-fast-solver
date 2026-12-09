"""Turn the GTAPAgg-format default mapping of the GTAP 12b package (default.txt, the classic 10x10
aggregation) into the FlexAgg text format that txt2har/runagg.bat read. Mobile endowments get the
template's dummy ETRAE of -2.0 (the model ignores ETRAE for mobile endowments)."""
import re
import sys
from pathlib import Path

source, target = Path(sys.argv[1]), Path(sys.argv[2])
text = source.read_text(encoding="latin-1")
sections = [s for i, s in enumerate(re.split(r"^=.*$", text, flags=re.M)) if i % 2 == 1]
entries = [[l for l in s.splitlines() if l.strip() and not l.strip().startswith("!")] for s in sections]
new_sectors = [l.split("&")[0].split()[0] for l in entries[0]]
sector_map = [(l.split("&")[0].split()[0], l.split("&")[1].split()[0]) for l in entries[1]]
new_regions = [l.split("&")[0].split()[0] for l in entries[2]]
region_map = [(l.split("&")[0].split()[0], l.split("&")[1].split()[0]) for l in entries[3]]
endowments = []
for l in entries[4]:
    parts = [p.strip() for p in l.split("&")]
    endowments.append((parts[0].split()[0], parts[1], parts[2]))
endowment_map = [(l.split("&")[0].split()[0], l.split("&")[1].split()[0]) for l in entries[5]]
assert len(sector_map) == 65 and len(region_map) == 163 and len(endowment_map) == 8
assert {new for _, new in sector_map} == set(new_sectors)
assert {new for _, new in region_map} == set(new_regions)

out = ["! FlexAgg mapping generated from the package's default.txt (the 10x10 GTAPAgg mapping)",
       "! Headers as the 12b aggcheck.tab/aggpar.tab read them: H1, H2, H6, M1, M2, M6, ETRE", ""]
out.append(f'{len(new_regions)} STRINGS LENGTH 12 header "H1" longname "Set AREG aggregated regions";')
out += new_regions + [""]
out.append(f'{len(new_sectors)} STRINGS LENGTH 12 header "H2" longname "Set ACOMM aggregated commodities";')
out += new_sectors + [""]
out.append(f'{len(endowments)} STRINGS LENGTH 12 header "H6" longname "Set AENDW aggregated endowments";')
out += [name for name, _, _ in endowments] + [""]
# the mapping reads of aggcheck.tab have no (by_elements), so the mappings are 1-based indices into
# the aggregated sets
out.append(f'{len(region_map)} integer header "M1" longname "Regional aggregation mapping";')
out += [f"{new_regions.index(new) + 1:<4}! {old} -> {new}" for old, new in region_map] + [""]
out.append(f'{len(sector_map)} integer header "M2" longname "Sectoral aggregation mapping";')
out += [f"{new_sectors.index(new) + 1:<4}! {old} -> {new}" for old, new in sector_map] + [""]
new_endowments = [name for name, _, _ in endowments]
out.append(f'{len(endowment_map)} integer header "M6" longname "Endowment aggregation mapping";')
out += [f"{new_endowments.index(new) + 1:<4}! {old} -> {new}" for old, new in endowment_map] + [""]
out.append(f'{len(endowments)} real header "ETRE" longname "Value of ETRAE for endowments";')
out += [(f"{value} ! sluggish" if kind == "sluggish" else "-2.0 ! mobile") for _, kind, value in endowments] + [""]
out.append("! END OF FILE")
target.write_text("\n".join(out) + "\n", encoding="ascii")
print(f"wrote {target}: {len(new_sectors)} sectors x {len(new_regions)} regions x {len(endowments)} endowments")
print("regions:", ", ".join(new_regions))
