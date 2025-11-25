import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

input_data = [
    {"model": "Sim_LAMMPS_Buckingham_ArimaYamasakiTorikai_2005_CeO__SM_328512278696_000", "species": "CeO", "model_shortname": "ArimaYamasakiTorikai_2005"},
    {"model": "Sim_LAMMPS_Buckingham_ArimaYoshidaMatsumoto_2014_PuUThNpO__SM_182981756100_000", "species": "PuUThNpO", "model_shortname": "ArimaYoshidaMatsumoto_2014"},
    {"model": "Sim_LAMMPS_Buckingham_CarreHorbachIspas_2008_SiO__SM_886641404623_000", "species": "SiO", "model_shortname": "CarreHorbachIspas_2008"},
    {"model": "Sim_LAMMPS_Buckingham_FangKeltyHe_2014_LaO__SM_576027677976_000", "species": "LaO", "model_shortname": "FangKeltyHe_2014"},
    {"model": "Sim_LAMMPS_Buckingham_FisherMatsubara_2005_NiO__SM_337243826931_000", "species": "NiO", "model_shortname": "FisherMatsubara_2005"},
    {"model": "Sim_LAMMPS_Buckingham_FreitasSantosColaco_2015_SiCaOAl__SM_154093256665_000", "species": "SiCaOAl", "model_shortname": "FreitasSantosColaco_2015"},
    {"model": "Sim_LAMMPS_Buckingham_GhoshSomayajuluArya_2015_ThCeO__SM_681317476351_000", "species": "ThCeO", "model_shortname": "GhoshSomayajuluArya_2015"},
    {"model": "Sim_LAMMPS_Buckingham_MatsuiAkaogi_1991_TiO__SM_690504433912_000", "species": "TiO", "model_shortname": "MatsuiAkaogi_1991"},
    {"model": "Sim_LAMMPS_Buckingham_MomenzadehBelovaMurch_2021_ZrYO__SM_376275128969_000", "species": "ZrYO", "model_shortname": "MomenzadehBelovaMurch_2021"},
    {"model": "Sim_LAMMPS_Buckingham_SayleCatlowMaphanga_2005_MnO__SM_757974494010_000", "species": "MnO", "model_shortname": "SayleCatlowMaphanga_2005"},
    {"model": "Sim_LAMMPS_Buckingham_SunStirnerHagston_2006_AlO__SM_466046725502_000", "species": "AlO", "model_shortname": "SunStirnerHagston_2006"},
    {"model": "Sim_LAMMPS_Buckingham_SunStirnerHagston_2006_MgO__SM_152356670345_000", "species": "MgO", "model_shortname": "SunStirnerHagston_2006"},
    {"model": "Sim_LAMMPS_Buckingham_Vaari_2015_FeO__SM_672759489721_000", "species": "FeO", "model_shortname": "Vaari_2015"},
    {"model": "Sim_LAMMPS_Buckingham_WangShinShin_2019_CrO__SM_295921111679_000", "species": "CrO", "model_shortname": "WangShinShin_2019"}
]

for data in input_data:
    model, species, model_shortname = data["model"], data["species"], data["model_shortname"]
    csv_datafile = f"buckingham-dimer-separation-{species}-FCC-{model_shortname}-10-2100.csv"
    png_plotfile = f"buckingham-dimer-separation-{species}-FCC-{model_shortname}-10-2100.png"
    
    try:
        # Read the CSV data into a pandas DataFrame
        df = pd.read_csv(csv_datafile)

        df = df[df['energy'] < 400]

        # Get unique species
        unique_species_pair = sorted(df['species'].unique())  

        # Create a new figure and axis
        fig, ax = plt.subplots(figsize=(13,10))

        # Loop through each unique species and plot energy vs separation
        for spec_pair in unique_species_pair:
            spec_pair_df = df[df['species'] == spec_pair]
            
            # Plot energy vs separation
            ax.plot(spec_pair_df['separation'], spec_pair_df['energy'], label=f'Energy ({spec_pair})', linestyle='-', linewidth=2)

        # Set labels and title
        ax.set_xlabel('separation')
        ax.set_ylabel('Energy')
        ax.set_title(f'Energy vs. separation for Dimer Species: {species} ({model})')

        # Add gridlines and legend
        ax.grid(True, which='both', linestyle='--', linewidth=0.5)
        ax.legend(title="Species", loc='upper right')

        # Adjust layout and display the plot
        plt.tight_layout()
        plt.savefig(png_plotfile)
        # plt.show()

    except FileNotFoundError:
        print(f"File {csv_datafile} not found. Skipping this model.")
    except Exception as e:
        print(f"An error occurred while processing {csv_datafile}: {e}")
