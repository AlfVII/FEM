import sys
sys.path.insert(0, '/home/alf/OpenMagnetics/FEM')
from fem_mas.mas_loader import load_mas
import json

# Load modified 1Hz file through mas_autocomplete
mas1 = load_mas('/home/alf/OpenMagnetics/MAS/examples/01_simple_inductor_etd34_n87_1Hz.json')

# Load original file through mas_autocomplete
mas0 = load_mas('/home/alf/OpenMagnetics/MAS/examples/01_simple_inductor_etd34_n87.json')

for label, mas in [("Original", mas0), ("1Hz modified", mas1)]:
    op = mas["inputs"]["operatingPoints"][0]
    exc = op["excitationsPerWinding"][0]["current"]
    proc = exc["processed"]
    print(f"\n{label}:")
    print(f"  frequency = {op['excitationsPerWinding'][0]['frequency']}")
    print(f"  peakToPeak = {proc['peakToPeak']}")
    print(f"  offset = {proc['offset']}")
    print(f"  rms = {proc['rms']}")
    print(f"  average = {proc['average']}")
    print(f"  waveform length = {len(exc['waveform']['data'])}")
    print(f"  waveform time range = {exc['waveform']['time'][0]} to {exc['waveform']['time'][-1]}")
    
    # Check harmonics fundamental amplitude
    harms = proc.get('harmonics', {})
    if harms and harms.get('amplitudes'):
        print(f"  DC harmonic = {harms['amplitudes'][0]}")
        print(f"  1st harmonic = {harms['amplitudes'][1]}")
