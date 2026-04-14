import json
import copy
from pathlib import Path

src = Path("/home/alf/OpenMagnetics/MAS/examples/01_simple_inductor_etd34_n87.json")
dst = Path("/home/alf/OpenMagnetics/MAS/examples/01_simple_inductor_etd34_n87_1Hz.json")

with open(src) as f:
    mas = json.load(f)

old_freq = 100000.0
new_freq = 1.0
scale = old_freq / new_freq  # 100000

for op in mas["inputs"]["operatingPoints"]:
    for exc in op["excitationsPerWinding"]:
        exc["frequency"] = new_freq
        # Scale waveform time arrays if present
        for key in ["current", "voltage"]:
            if key in exc and "waveform" in exc[key] and "time" in exc[key]["waveform"]:
                times = exc[key]["waveform"]["time"]
                if isinstance(times, list):
                    exc[key]["waveform"]["time"] = [t * scale for t in times]

with open(dst, "w") as f:
    json.dump(mas, f, indent=2)

print(f"Wrote {dst}")
print(f"Frequency changed from {old_freq} Hz to {new_freq} Hz")
print(f"Waveform time arrays scaled by {scale}")
