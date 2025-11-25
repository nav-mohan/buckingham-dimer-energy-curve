import ase
from ase.calculators.kim.kim import KIM, get_model_supported_species
import kim_tools.ase as kim_ase_utils
from ase import Atoms
import numpy as np
import math

import sys
sys.path.append('/h/mohan227/allegro-issues/')
from simplelogger import SimpleLogger
from simplecsv import SimpleCSV


input_data = [
  {
    "model": "Sim_LAMMPS_Buckingham_ArimaYamasakiTorikai_2005_CeO__SM_328512278696_000",
    "species": "CeO",
    "model_shortname": "ArimaYamasakiTorikai_2005"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_ArimaYoshidaMatsumoto_2014_PuUThNpO__SM_182981756100_000",
    "species": "PuUThNpO",
    "model_shortname": "ArimaYoshidaMatsumoto_2014"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_CarreHorbachIspas_2008_SiO__SM_886641404623_000",
    "species": "SiO",
    "model_shortname": "CarreHorbachIspas_2008"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_FangKeltyHe_2014_LaO__SM_576027677976_000",
    "species": "LaO",
    "model_shortname": "FangKeltyHe_2014"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_FisherMatsubara_2005_NiO__SM_337243826931_000",
    "species": "NiO",
    "model_shortname": "FisherMatsubara_2005"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_FreitasSantosColaco_2015_SiCaOAl__SM_154093256665_000",
    "species": "SiCaOAl",
    "model_shortname": "FreitasSantosColaco_2015"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_GhoshSomayajuluArya_2015_ThCeO__SM_681317476351_000",
    "species": "ThCeO",
    "model_shortname": "GhoshSomayajuluArya_2015"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_MatsuiAkaogi_1991_TiO__SM_690504433912_000",
    "species": "TiO",
    "model_shortname": "MatsuiAkaogi_1991"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_MomenzadehBelovaMurch_2021_ZrYO__SM_376275128969_000",
    "species": "ZrYO",
    "model_shortname": "MomenzadehBelovaMurch_2021"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_SayleCatlowMaphanga_2005_MnO__SM_757974494010_000",
    "species": "MnO",
    "model_shortname": "SayleCatlowMaphanga_2005"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_SunStirnerHagston_2006_AlO__SM_466046725502_000",
    "species": "AlO",
    "model_shortname": "SunStirnerHagston_2006"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_SunStirnerHagston_2006_MgO__SM_152356670345_000",
    "species": "MgO",
    "model_shortname": "SunStirnerHagston_2006"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_Vaari_2015_FeO__SM_672759489721_000",
    "species": "FeO",
    "model_shortname": "Vaari_2015"
  },
  {
    "model": "Sim_LAMMPS_Buckingham_WangShinShin_2019_CrO__SM_295921111679_000",
    "species": "CrO",
    "model_shortname": "WangShinShin_2019"
  }
]


dmin = 1.0
dmax = 25.0
del_d = 0.1
nd = math.ceil((dmax-dmin)/del_d)

for data in input_data:
    model,species,model_shortname = data["model"], data["species"], data["model_shortname"]
    logfilename = f"buckingham-dimer-separation-{''.join(species)}-FCC-{model_shortname}-10-2100.log"
    csv_outfile = f"buckingham-dimer-separation-{''.join(species)}-FCC-{model_shortname}-10-2100.csv"
    logger = SimpleLogger(logfilename)
    csvwriter = SimpleCSV(["species", "separation", "force", "energy",], csv_outfile)

    species = get_model_supported_species(model)
    calc = KIM(model)

    for i in range(len(species)):
        for j in range(i,len(species)):
            si,sj = species[i],species[j]
            for k in range(nd):
                d = dmin + k*del_d
                dimer = Atoms([si,sj], 
                              positions = [(0,0,0),(d,0,0)], 
                              cell = (5*d,5*d,5*d),
                              pbc = False
                            )
                dimer.calc = calc
                f = np.nan
                e = np.nan
                try:
                    f = dimer.get_forces()
                except:
                    logger.info(f"FORCE failed for {model} with {si}--{sj}")
                try:
                    e = dimer.get_potential_energy()
                except:
                    logger.info(f"ENERGY failed for {model} with {si}--{sj}")
                csvrow = [[si,sj],d,f[0][0],e]
                csvwriter.append(csvrow)



