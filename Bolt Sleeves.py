#%%
#Metric_class
metric_bolt_classes = {
    "4.6": {
        "material_and_heat_treatment": "Low or medium carbon steel (not heat-treated)",
        "min_tensile_strength_mpa": 400,
        "rough_inch_equivalent": "Below SAE Grade 2",
    },
    "4.8": {
        "material_and_heat_treatment": "Low or medium carbon steel (not heat-treated)",
        "min_tensile_strength_mpa": 420,
        "rough_inch_equivalent": "Below SAE Grade 2",
    },
    "5.8": {
        "material_and_heat_treatment": "Low or medium carbon steel (not heat-treated)",
        "min_tensile_strength_mpa": 520,
        "rough_inch_equivalent": "Similar to SAE Grade 2",
    },
    "8.8": {
        "material_and_heat_treatment": "Medium carbon steel, quenched and tempered",
        "min_tensile_strength_mpa": "800 (<=16mm) / 830 (>16mm)",
        "rough_inch_equivalent": "SAE Grade 5",
    },
    "9.8": {
        "material_and_heat_treatment": "Medium carbon steel, quenched and tempered (<=16mm)",
        "min_tensile_strength_mpa": 900,
        "rough_inch_equivalent": "Between SAE Grade 5 and Grade 8",
    },
    "10.9": {
        "material_and_heat_treatment": "Alloy steel, quenched and tempered",
        "min_tensile_strength_mpa": 1000,
        "rough_inch_equivalent": "SAE Grade 8",
    },
    "12.9": {
        "material_and_heat_treatment": "Alloy steel, quenched and tempered",
        "min_tensile_strength_mpa": 1220,
        "rough_inch_equivalent": "Exceeds SAE Grade 8",
    },
}
#%%
#Inputs

import math
d = 8                      #mm, bolt diameter
bolt_class = "10.9"
L_sleeve = 50.8             #mm, length of the sleeve (2in)
FS = 3                      #factor of safety
Sy_sleeve = 250             #MPa, yield of sleeve (A36 / mild steel = 250, 1018 DOM = 370)
E = 200000                  #MPa, steel
torque = 0                  #N*m, max torque (0 = use bolt proof load instead)
K = 0.2                     #nut factor (0.2 dry, 0.15 oiled)
K_end = 1.0                 #effective length factor for buckling (1.0 conservative)

#%%
#--------------------Calculations--------------------
#Proof strength of each class in MPa (ISO 898-1), [d <= 16mm, d > 16mm]
proof_strength = {
    "4.6": [225, 225],
    "4.8": [310, 310],
    "5.8": [380, 380],
    "8.8": [580, 600],
    "9.8": [650, 650],
    "10.9": [830, 830],
    "12.9": [970, 970],
}

#Coarse thread pitch in mm
pitch = {3: 0.5, 4: 0.7, 5: 0.8, 6: 1.0, 8: 1.25, 10: 1.5, 12: 1.75,
         14: 2.0, 16: 2.0, 20: 2.5, 24: 3.0, 30: 3.5}

#Clearance hole in mm (normal fit), used as the inner diameter of the sleeve
clearance_hole = {3: 3.4, 4: 4.5, 5: 5.5, 6: 6.6, 8: 9.0, 10: 11.0, 12: 13.5,
                  14: 15.5, 16: 17.5, 20: 22.0, 24: 26.0, 30: 33.0}

#Bolt load
p = pitch[d]
A_t = math.pi/4 * (d - 0.9382*p)**2         #mm^2, tensile stress area

if d <= 16:
    Sp = proof_strength[bolt_class][0]
else:
    Sp = proof_strength[bolt_class][1]

F_proof = Sp * A_t                          #N, most the bolt can clamp before yielding

if torque > 0:
    F_torque = torque*1000 / (K*d)          #N, preload from torque
    F = min(F_torque, F_proof)
else:
    F = F_proof

#Sleeve size from crushing
ID = clearance_hole[d]
A_req = FS * F / Sy_sleeve                  #mm^2
OD = math.sqrt(ID**2 + 4*A_req/math.pi)
OD = math.ceil(OD*2)/2                      #round up to nearest 0.5 mm

#Buckling check, make the OD bigger until it passes
FS_buckling = 0
while FS_buckling < FS:
    A = math.pi/4 * (OD**2 - ID**2)
    I = math.pi/64 * (OD**4 - ID**4)
    r = math.sqrt(I/A)
    slenderness = K_end*L_sleeve / r
    Cc = math.sqrt(2*math.pi**2*E / Sy_sleeve)

    if slenderness < Cc:
        sigma_cr = Sy_sleeve * (1 - slenderness**2/(2*Cc**2))      #Johnson (short column)
    else:
        sigma_cr = math.pi**2*E / slenderness**2                   #Euler (long column)

    FS_buckling = sigma_cr*A / F
    if FS_buckling < FS:
        OD = OD + 0.5

t = (OD - ID)/2
sigma = F / A
FS_crush = Sy_sleeve / sigma

#%%
#Results
print(f"Bolt: M{d} x {p}, class {bolt_class}")
print(f"Tensile stress area = {A_t:.1f} mm^2")
print(f"Design load F = {F:.0f} N")
print()
print(f"Sleeve ID = {ID} mm")
print(f"Sleeve OD = {OD} mm")
print(f"Wall thickness t = {t:.2f} mm")
print(f"Length = {L_sleeve} mm")
print()
print(f"Stress = {sigma:.1f} MPa,  FS crushing = {FS_crush:.2f}")
print(f"Slenderness = {slenderness:.1f},  FS buckling = {FS_buckling:.2f}")
# %%
