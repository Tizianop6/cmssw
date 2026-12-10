
    
  
#!/usr/bin/env python3
"""Generate Run 3 stau fragments. Run from CMSSW_BASE/src, or use --output-dir.

Only MASS_POINT varies. The referenced particle, SLHA and PDT data files must
already be available in CMSSW; this script does not generate them.
"""

import argparse
from pathlib import Path


MASSES = [247, 308, 432, 557, 651, 745, 871, 1029, 1218, 1409, 1599]

TEMPLATE = '''FLAVOR = 'stau'
COM_ENERGY = 14000. # GeV
MASS_POINT = {mass}   # GeV
PROCESS_FILE = 'SimG4Core/CustomPhysics/data/RhadronProcessList.txt'
PARTICLE_FILE = 'Configuration/Generator/data/particles_%s_%d_GeV.txt' % (FLAVOR, MASS_POINT)
SLHA_FILE = 'Configuration/Generator/data/isa-slha%dGeV.out' % MASS_POINT
PDT_FILE = 'Configuration/Generator/data/hscppythiapdt%s%d.tbl'  % (FLAVOR, MASS_POINT)
USE_REGGE = False

import FWCore.ParameterSet.Config as cms
from Configuration.Generator.Pythia8CommonSettings_cfi import *
from Configuration.Generator.PSweightsPythia.PythiaPSweightsSettings_cfi import *
from Configuration.Generator.MCTunesRun3ECM13p6TeV.PythiaCP5Settings_cfi import *


generator = cms.EDFilter("Pythia8ConcurrentGeneratorFilter",
    pythiaPylistVerbosity = cms.untracked.int32(0),
    pythiaHepMCVerbosity = cms.untracked.bool(False),
    comEnergy = cms.double(COM_ENERGY),
    maxEventsToPrint = cms.untracked.int32(0),
    SLHAFileForPythia8 = cms.string('%s' % SLHA_FILE),
    PythiaParameters = cms.PSet(
        pythia8CommonSettingsBlock,
        pythia8CP5SettingsBlock,
        pythia8PSweightsSettingsBlock,
        processParameters = cms.vstring(
          'SUSY:all = on',
          'RHadrons:allow  = off',
          'SUSY:idA = 1000015',
          'SUSY:idB = 1000015',
          '1000015:mayDecay = off',

          ),
        parameterSets = cms.vstring(
            'pythia8CommonSettings',
            'pythia8CP5Settings',
            'pythia8PSweightsSettings',
            'processParameters'
            )
        )
)

generator.hscpFlavor = cms.untracked.string(FLAVOR)
generator.massPoint = cms.untracked.int32(MASS_POINT)
generator.slhaFile = cms.untracked.string(SLHA_FILE)
generator.processFile = cms.untracked.string(PROCESS_FILE)
generator.particleFile = cms.untracked.string(PARTICLE_FILE)
generator.pdtFile = cms.FileInPath(PDT_FILE)
generator.useregge = cms.bool(USE_REGGE)

genfilter = cms.EDFilter("MCParticlePairFilter",
    Status = cms.untracked.vint32(1, 1),
    MinPt = cms.untracked.vdouble(0., 0.),
    MinP = cms.untracked.vdouble(0., 0.),
    MaxEta = cms.untracked.vdouble(100., 100.),
    MinEta = cms.untracked.vdouble(-100, -100),
    ParticleCharge = cms.untracked.int32(0),
    ParticleID1 = cms.untracked.vint32(1000015),
    ParticleID2 = cms.untracked.vint32(1000015)
)

ProductionFilterSequence = cms.Sequence(generator*genfilter)
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--output-dir', type=Path,
        default=Path('./'),
        help='Output directory (default: Configuration/GenProduction/python)',
    )
    parser.add_argument('--overwrite', action='store_true',
                        help='Replace existing fragments with the same names')
    args = parser.parse_args()
    paths = [args.output_dir / f'HSCP_Stau_M_{mass}_TuneCP5_13p6TeV_pythia8_cfi.py'
             for mass in MASSES]
    existing = [str(path) for path in paths if path.exists()]
    if existing and not args.overwrite:
        parser.error('Files already exist; use --overwrite to replace them:\n' + '\n'.join(existing))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for mass, path in zip(MASSES, paths):
        with path.open('w' if args.overwrite else 'x', encoding='utf-8') as handle:
            handle.write(TEMPLATE.format(mass=mass))
        print(path)
    print(f'Generated {len(paths)} fragments.')


if __name__ == '__main__':
    main()

