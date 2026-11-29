import numpy as np
import os
import sys 
import csv
from ase.io import read, write
import shutil

at_ener_G = {  'H' : -3.45099,
               'O' : -7.43350,
               'C' : -8.30453,
                }


species_name = {'C' : 'C', 'CH' : 'CH', 'CH2' : 'CHH', 'H2CO' : 'HHCO', 'H2COH' : 'HHCOH', 'H2COO' : 'HHCOO', 'H2COOH' : 'HHCOOH', 'CH3' : 'CHHH', 'H3CO' : 'HHHCO', 'HCO' : 'HCO', 'HCOH' : 'HCOH', 'HCOOH' : 'HCOOH', 'CO' : 'CO', 'CO2' : 'COO', 'COH' : 'COH', 'COOH' : 'COOH', 'HCOO' : 'HCOO', 'H' : 'H', 'O' : 'O', 'OH' : 'OH', 'CO2_to_HCOO' : 'COO', 'CO2_to_COOH' : 'COO' }

val = {'Ti':12, 'C':4, 'O':6, 'H':1}


def get_freq():
    # Create a dictionary with the frequencies information
    # and a file with only the frequencies
    # Also shows if there is an imaginary frequency
    os.system('grep cm-1 OUTCAR > frequencies_file.txt')
    freqs = {}
    imaginary = False
    with open('frequencies_file.txt', 'r') as fout :
        for line in fout :
            val = float(line.split()[-2])
            if val >= 6.9 :
                freqs[line.split()[0]] = { 'frequency' : line.split()[1], 'Value/eV' : val/1000 }
            else :
                freqs[line.split()[0]] = { 'frequency' : line.split()[1], 'Value/eV' : 6.9/1000 }
            if '/i' in line.split()[1] :
                imaginary = True
    return freqs, imaginary

def get_ZPE(freqs):
    # Get the ZPE from the frequenc dictionary
    ZPE = 0
    for freq in freqs :
        if '/i' not in freqs[freq]['frequency'] :
            ZPE += 0.5*freqs[freq]['Value/eV']
    return ZPE


def get_Svib(freqs,T=298.15):
    # Get the vibrational entropy from the frequency dictionary
    kB = 8.617333262e-5 # in eV K-1
    Svib = 0
    for freq in freqs :
        if '/i' not in freqs[freq]['frequency'] :
            nu = freqs[freq]['Value/eV']/(kB*T)
            Svib += (nu / (np.exp(nu) - 1)) - (np.log(1 - np.exp(-nu)))
    Svib = kB*Svib
    TS = T*Svib
    return Svib, TS


def get_FE(energy,name,surf_ener,at_ener_dict):
    # Calculate the formation energy of a species based on
    # the energy of the adsorbate, the surface energy
    # and the energies of the atoms of the molecule
    # obtained from name of the molecule and the
    # at_ener_dict that contains the energy of each atom
    mol_ener = 0
    for at in name :
        mol_ener += at_ener_dict[at]
    FE = energy - surf_ener - mol_ener
    return FE


def get_energy():
    # Get the energy from OSZICAR
    files = list(filter(os.path.isfile, os.listdir()))
    if 'OSZICAR' in files :
        with open('OSZICAR', 'r') as fin :
            oszi = fin.readlines()
            energy = float(oszi[-1].split()[4])

    else :
        energy = 0
    return energy

def get_grand_energy(valence):
    files = list(filter(os.path.isfile, os.listdir()))
    if 'run.log' in files :
       with open('run.log', 'r') as fin :
           log = fin.readlines()
           data = log[-3].split()
           ind = int(data[0])
           Nq = float(data[1])
           efermi = float(data[3])
           shift = float(data[2])
    if 'out-'+str(ind) in files :
        with open('OSZICAR', 'r') as fin :
            oszi = fin.readlines()
            energy = float(oszi[-1].split()[4])
    if 'POSCAR' in files :
        with open('POSCAR', 'r') as fin:
            for i in range(5):
                fin.readline()
            at = fin.readline().split()
            n_at = fin.readline().split()

    No = 0
    for i in range(len(at)):
        No += valence[at[i]]*float(n_at[i])

    grand_energy = energy - ((Nq -No)*efermi)
    return grand_energy

surf_energies = []

surfaces = ['anodic_intense', 'anodic_intense-interface', 'anodic_intense-interface-GCDFTushe428', 'anodic_intense-interface-GCDFTushe466', 'anodic_intense-interface-GCDFTushe507', 'anodic_mild', 'cathodic_intense', 'cathodic_intense-interface', 'cathodic_mild', 'cathodic_mild-interface']

with open('data.csv', 'w') as file :
    writer = csv.writer(file)
    heading = ['Surface Model-Site', 'Species Name', 'DFT Energy', 'ZPE', 'T*Svib', 'G', 'FE(G)', 'Freqs', 'Imaginary']
    
    writer.writerow(heading)
    path = os.getcwd()

    for surf in surfaces:
        path_surf = os.path.join(path, surf)
        os.chdir(path_surf)
        path_slab = os.path.join(path_surf, 'Slab')
        os.chdir(path_slab)
        if (surf.split('-')[-1] == 'GCDFTushe428') or (surf.split('-')[-1] == 'GCDFTushe466') or (surf.split('-')[-1] == 'GCDFTushe507'): 
            slab_energy = get_grand_energy(val)
        else : 
            slab_energy = get_energy()
        path_slab_freq =  os.path.join(path_slab, 'Freqs')
        os.chdir(path_slab_freq)
        fr, im = get_freq()
        ZPE_slab = get_ZPE(fr)
        Sv_slab, TS_slab = get_Svib(fr, 298.15)
        G_slab = slab_energy + ZPE_slab - TS_slab 
        os.chdir(path_surf)
        surf_energies.append(G_slab)

        path_adsorbates = os.path.join(path_surf, 'Adsorbates')
        os.chdir(path_adsorbates)
        species = list(filter(os.path.isdir, os.listdir()))
        for spec in species :
            path_spec = os.path.join(path_adsorbates, spec)
            os.chdir(path_spec)
            name = species_name[spec]
            if (surf.split('-')[-1] == 'GCDFTushe428') or (surf.split('-')[-1] == 'GCDFTushe466') or (surf.split('-')[-1] == 'GCDFTushe507'):
                energy = get_grand_energy(val)
            else :
                energy = get_energy()
            path_frec = os.path.join(path_spec, 'Freqs')
            os.chdir(path_frec)
            fr, im = get_freq()
            ZPE = get_ZPE(fr)
            Sv, TS = get_Svib(fr, 298.15)
            os.chdir(path_spec)
            G = energy + ZPE - TS
            FE_G = get_FE(G, name, G_slab, at_ener_G)
            # add the FE of CH4(g) to O and OH
            if spec == 'O' :
                FE_G = FE_G - 1.35425 
            if spec == 'OH':
                FE_G = FE_G - 1.35425


            writer.writerow([surf, spec, energy, ZPE, TS, G, FE_G, fr, im])
        os.chdir(path_surf)
    os.chdir(path)

surf_energies_cov = []

surfaces_cov = [
'1OH-8O-SAC_anodic-interface',
'1OH-8O-SAC_cathodic-interface',
'2OH-7O-SAC_anodic-interface',
'2OH-7O-SAC_cathodic-interface',
'3OH-6O-SAC_anodic-interface',
'3OH-6O-SAC_cathodic-interface',
'4OH-5O-SAC_anodic-interface',
'4OH-5O-SAC_cathodic-interface',
'5OH-4O-SAC_anodic-interface',
'5OH-4O-SAC_cathodic-interface',
'6OH-3O-SAC_anodic-interface',
'6OH-3O-SAC_cathodic-interface',
'1F-8O-SAC_anodic-interface',
'1F-8O-SAC_cathodic-interface',
'2F-7O-SAC_anodic-interface',
'2F-7O-SAC_cathodic-interface',
'3F-6O-SAC_anodic-interface',
'3F-6O-SAC_cathodic-interface',
'4F-5O-SAC_anodic-interface',
'4F-5O-SAC_cathodic-interface',
'5F-4O-SAC_anodic-interface',
'5F-4O-SAC_cathodic-interface'
]

with open('data_cov.csv', 'w') as file :
    writer = csv.writer(file)
    heading = ['Surface Model-Site', 'Species Name', 'DFT Energy', 'ZPE', 'T*Svib', 'G', 'FE(G)', 'Freqs', 'Imaginary']

    writer.writerow(heading)
    path = os.getcwd()

    for surf in surfaces_cov:
        path_surf = os.path.join(path, surf)
        os.chdir(path_surf)
        path_slab = os.path.join(path_surf, 'Slab')
        os.chdir(path_slab)
        slab_energy = get_energy()
        path_slab_freq =  os.path.join(path_slab, 'Freqs')
        os.chdir(path_slab_freq)
        fr, im = get_freq()
        ZPE_slab = get_ZPE(fr)
        Sv_slab, TS_slab = get_Svib(fr, 298.15)
        G_slab = slab_energy + ZPE_slab - TS_slab
        os.chdir(path_surf)
        surf_energies_cov.append(G_slab)

        path_adsorbates = os.path.join(path_surf, 'Adsorbates')
        os.chdir(path_adsorbates)
        species = list(filter(os.path.isdir, os.listdir()))
        for spec in species :
            path_spec = os.path.join(path_adsorbates, spec)
            os.chdir(path_spec)
            name = species_name[spec]
            energy = get_energy()
            path_frec = os.path.join(path_spec, 'Freqs')
            os.chdir(path_frec)
            fr, im = get_freq()
            ZPE = get_ZPE(fr)
            Sv, TS = get_Svib(fr, 298.15)
            os.chdir(path_spec)
            G = energy + ZPE - TS
            FE_G = get_FE(G, name, G_slab, at_ener_G)

            writer.writerow([surf, spec, energy, ZPE, TS, G, FE_G, fr, im])
        os.chdir(path_surf)
    os.chdir(path)


gcdft = ['GCDFT_-0.2', 'GCDFT_-0.4', 'GCDFT_-0.78', 'GCDFT_-1', 'GCDFT_-1.2']

with open('gcdft_data.csv', 'w') as file :
    writer = csv.writer(file)
    heading = ['Surface Model-Site', 'Potential', 'Species Name', 'DFT Energy', 'ZPE', 'T*Svib', 'G', 'Freqs', 'Imaginary']

    writer.writerow(heading)
    path = os.getcwd()

    for surf in gcdft:
        path_surf = os.path.join(path, surf)
        os.chdir(path_surf)
        pot = float(surf.split('_')[-1])
        species = list(filter(os.path.isdir, os.listdir()))
        for spec in species :
            path_spec = os.path.join(path_surf, spec)
            os.chdir(path_spec)
            energy = get_grand_energy(val)
            path_frec = os.path.join(path_spec, 'Freqs')
            os.chdir(path_frec)
            fr, im = get_freq()
            ZPE = get_ZPE(fr)
            Sv, TS = get_Svib(fr, 298.15)
            os.chdir(path_spec)
            G = energy + ZPE - TS

            writer.writerow([surf, pot, spec, energy, ZPE, TS, G, fr, im])
        os.chdir(path_surf)
    os.chdir(path)



with open('surfaces.csv', 'w') as file :
    writer = csv.writer(file)
    heading = ['Surface Model-Site', 'G']
    writer.writerow(heading)
    for i, surf in enumerate(surfaces) :
        writer.writerow([surf, surf_energies[i]])

with open('surfaces_cov.csv', 'w') as file :
    writer = csv.writer(file)
    heading = ['Surface Model-Site', 'G']
    writer.writerow(heading)
    for i, surf in enumerate(surfaces_cov) :
        writer.writerow([surf, surf_energies_cov[i]])
