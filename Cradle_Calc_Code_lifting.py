#%%
#-------------------------Imports--------------------------
import numpy as np
import matplotlib.pyplot as plt
from math import factorial

#------------------------------TBM Measurements and Geometry--------------------------
r_cm  = 29.619 #cm                    #radius of TBM
d_cm  = r_cm*2 #cm                    #diameter of TBM
d_in = d_cm/2.54 #in                  #diameter of TBM
r  = ((r_cm/100)*3.281*12) #in        #radius of TBM
L  = 97.8 #in                         #total length of TBM
L1 = 40.5 #in                         #length of TBM section 1 (75% of weight)
L2 = 27.3 #in                         #length of TBM section 2 (10%)
L3 = 30 #in                           #length of TBM section 3 (15%)
w_tbm_kg = 516.8 #kg                  #total weight of TBM
w_tbm_lb = w_tbm_kg*2.20462 #lb       #total weight of TBM (1137 lb)
w1 = (w_tbm_lb*.75)/L1 #lb/in         #weight per unit length, section 1
w2 = (w_tbm_lb*.10)/L2 #lb/in         #weight per unit length, section 2
w3 = (w_tbm_lb*.15)/L3 #lb/in         #weight per unit length, section 3
if abs(L1 + L2 + L3 - L) > 0.05:
    print(f"WARNING: L1+L2+L3 = {L1+L2+L3:.1f} in but L = {L:.1f} in")

#------------------------TBM Forces on the Tube--------------------------
d_opening = 6.5 #in                     #total width of the opening for the torque reaction system
h_opening = 1.5 #in                 #height of the opening for the torque reaction system
d_tube = d_opening / 2 #in             #tube contact distance from TBM centreline
u_static = 0.8                             #friction coefficient, TBM on steel tube; worst case friction scenario
F = w_tbm_lb #lb                    #force along the radius
theta = np.arcsin(d_tube/r) #rad    #contact angle
theta_deg = np.degrees(theta) #deg  #contact angle
h = r*np.cos(theta) #in             #height of the TBM centreline above the tube
h_outer_to_beam_top =  r - h #in              #height of the torque reaction system to height of beam
h_beam = round(h_outer_to_beam_top + h_opening, 2) #in  #height of beam required given the width of the torque reaction system opening
F_x = F*np.sin(theta) #lb           #sideways part
F_y = F*np.cos(theta) #lb           #vertical part
Friction_force = u_static*F #lb            #along the beam
print("The height of the beam required to hold the TBM at the given Torque system opening is:", f"{h_beam:.2f} in")
print("Force in the vertical direction:", f"{F_y:.2f} lb")
print("Force in the horizontal direction:", f"{F_x:.2f} lb")
print("Angle of contact:", f"{theta_deg:.2f} deg")
#-------------------------AISC Tube: HSS 2x2x1/4--------------------------
#Need to change if tube dimensions change
# Section properties per member (AISC HSS; check against your tables)
SECTIONS = {
    "HSS2x2x1/4": dict(A=1.51,  I_x=0.747, Z_x=0.964, S_x=0.747, r_x=0.704, I_y=0.747, Z_y=0.964, S_y=0.747, r_y=0.704, t=0.233, b=2.0, h=2.0, w=5.41/12),
    "HSS2x2x3/16": dict(A=1.19, I_x=0.641, Z_x=0.797, S_x=0.641, r_x=0.733, I_y=0.641, Z_y=0.797, S_y=0.641, r_y=0.733, t=0.147, b=2.0, h=2.0, w=4.32/12),
    "HSS2x2x1/8": dict(A=0.840, I_x=0.486, Z_x=0.584, S_x=0.486, r_x=0.761, I_y=0.486, Z_y=0.584, S_y=0.486, r_y=0.761, t=0.116, b=2.0, h=2.0, w=3.05/12),
    "HSS3x2x1/4": dict(A=1.97,  I_x=2.13, Z_x=1.83, S_x=1.42, r_x=1.04, I_y=1.11, Z_y=1.38, S_y=1.11, r_y=0.751, t=0.233, b=2.0, h=3.0, w=7.11/12),
}
load_beam = SECTIONS["HSS2x2x1/4"]  #chose beam based on height specifications h_beam (prints in this cell)
tie_sec  = SECTIONS["HSS2x2x1/8"]
side_sec = SECTIONS["HSS2x2x1/8"]
lifting_beams = [tie_sec, side_sec]

A = load_beam["A"] #in^2                       #area per AISC HSS tables
t = load_beam["t"] #in                         #design wall thickness per AISC HSS tables
h = load_beam["h"] #in                         #height
b = load_beam["b"] #in                         #width
I_x, Z_x, S_x, r_x = load_beam["I_x"], load_beam["Z_x"], load_beam["S_x"], load_beam["r_x"]   #strong axis: in^4, in^3, in^3, in
I_y, Z_y, S_y, r_y = load_beam["I_y"], load_beam["Z_y"], load_beam["S_y"], load_beam["r_y"]   #weak axis:   in^4, in^3, in^3, in
J = 2*t*(b-t)**2*(h-t)**2/((b-t)+(h-t))   #in^4, torsional constant (thin closed tube)

b_t = (b - 3*t)/t                         #flange flat-width ratio
h_t = (h - 3*t)/t                         #web flat-width ratio
Q_x = (b*t)*((h-t)/2) + t*((h/2)-t)**2    #in^3, first moment for vertical shear
Q_y = (h*t)*((b-t)/2) + t*((b/2)-t)**2    #in^3, first moment for sideways shear
A_m = (b-t)*(h-t) #in^2                   #area enclosed by wall centreline (torsion)

#------------------------Material--------------------------
E  = 29000000 #psi                  #modulus of elasticity
Fy = 32000 #psi                     #yield strength (worst case)
Fy_shear = 0.6*Fy #psi              #shear AND torsional yield (AISC G and H3)
Fu = 45000 #psi                     #tensile strength of the tube (A500 Gr. A; change to match your Fy)
F_EXX = 70000 #psi                  #weld metal strength (E70 electrode / ER70S wire)
#------------------------Cradle--------------------------
w_cradle_kg = 107 #kg                 #weight of cradle
w_cradle_lb = w_cradle_kg*2.20462 #lb #weight of cradle (235.9 lb)
#%%
#================== BEAM ON 4 TIES: REACTIONS, SHEAR, MOMENT, DEFLECTION ==================
CASE = "point"      # "point"  = all of W as one point load on one beam (worst case)
                    # "normal" = machine spread along both beams (75/10/15 split)
DISTRIBUTION = "one"        #One means all forces on one of the load bearing beams, two means it is split between the two
PLOT = True         # "lifting" = forces that occur when lifting the TBM (vertical and horizontal)
LIFTING = True      # True = cradle is hung from 2 straps: cases are scaled by the dynamic load

dist_forces = 2 if DISTRIBUTION == "two" else 1
gravity_in = 386.1                    # in/s^2, gravity in inches
acceleration_lift = .5*gravity_in                # in/s^2, acceleration of the lift
DF = 1 + (acceleration_lift/gravity_in) if LIFTING else 1.0     #dynamic factor

L_beam   = 88.5                       # in, beam length
ties     = [1.0, 29.6, 59.0, 87.5]    # in, tie centres (x from front end of beam)
#ties     = [0, 1, 87.5, 88.5]
overhang = (L - L_beam)/2             # in, machine past each beam end
a_pt     = (ties[0] + ties[1])/2      # in, point load at mid first span
span_max = max(np.diff(ties))         # in, longest span between ties
xs = np.linspace(0, L_beam, 2001)

def mac(x, s, n):
    """Macaulay term <x - s>^n / n!  (n = 0 gives a step that switches on past s)."""
    x = np.asarray(x, float)
    return np.where(x > s, (x - s)**n, 0.0) / factorial(n)

def loads_term(x, point_loads, dist_loads, n):
    """Known-load part of the n-th Macaulay function (n=0: V, n=1: M, n=3: EI*y)."""
    out = sum(P*mac(x, s, n) for P, s in point_loads)
    out = out + sum(q*(mac(x, x0, n+1) - mac(x, x1, n+1)) for q, x0, x1 in dist_loads)
    return out

def solve_beam(point_loads, dist_loads, I_used):
    """Solve the 6x6 (y = 0 at 4 ties, sum F, sum M). Returns R, V, M, y on xs."""
    A_mat = [[float(mac(x, s, 3)) for s in ties] + [x, 1.0] for x in ties]
    rhs   = [float(loads_term(x, point_loads, dist_loads, 3)) for x in ties]
    A_mat += [[1, 1, 1, 1, 0, 0], ties + [0, 0]]
    rhs   += [sum(P for P, _ in point_loads) + sum(q*(x1-x0) for q, x0, x1 in dist_loads),
              sum(P*s for P, s in point_loads) + sum(q*(x1-x0)*(x0+x1)/2 for q, x0, x1 in dist_loads)]
    *R, C1, C2 = np.linalg.solve(np.array(A_mat), np.array(rhs))

    def f(n):  # reactions minus loads, n-th Macaulay function
        return sum(Ri*mac(xs, s, n) for Ri, s in zip(R, ties)) - loads_term(xs, point_loads, dist_loads, n)
    V, M = f(0), f(1)
    y = (f(3) + C1*xs + C2) / (E*I_used)
    return np.array(R), V, M, y

def peak(arr):
    i = np.argmax(abs(arr)); return abs(arr[i]), xs[i]

# ---- Vertical and horizontal loads for the chosen case ----
# SIGN CONVENTION: loads are entered as (P, x) or (q, x0, x1).
#   positive P/q = DOWNWARD (opposite the tie reactions)
#   negative P/q = UPWARD   (e.g. a lift point pulling up on the beam)
# Reactions R come out positive = tie pushes UP on beam, negative = tie in tension (holding beam down).

if CASE == "point":
    F_vert = F if LIFTING else F_y
    if DISTRIBUTION == "one":
        vert_pts,  vert_dist  = [(F_vert, a_pt)], []
        horiz_pts, horiz_dist = [(F_x, a_pt)], []
    elif DISTRIBUTION == "two":
        vert_pts,  vert_dist  = [(F_vert/2, a_pt)], []
        horiz_pts, horiz_dist = [(F_x/2, a_pt)], []
    else:
        raise ValueError("DISTRIBUTION must be 'one' or 'two'")
elif CASE == "normal":
    if DISTRIBUTION == "one":
        x12 = L1 - overhang                 # end of section 1 on the beam
        x23 = x12 + L2                      # end of section 2 on the beam
        q1, q2, q3 = w1, w2, w3       # vertical lb/in on one beam (full machine)
        vert_dist = [(q1, 0, x12), (q2, x12, x23), (q3, x23, L_beam)]
        vert_pts  = [(q1*overhang, 0.0), (q3*overhang, L_beam)]          # overhanging machine
        horiz_dist = [(q*np.tan(theta), x0, x1) for q, x0, x1 in vert_dist]
        horiz_pts  = [(P*np.tan(theta), x) for P, x in vert_pts]
    elif DISTRIBUTION == "two":
        x12 = L1 - overhang                 # end of section 1 on the beam
        x23 = x12 + L2                      # end of section 2 on the beam
        q1, q2, q3 = w1/2, w2/2, w3/2       # vertical lb/in on both beams (full machine)
        vert_dist = [(q1, 0, x12), (q2, x12, x23), (q3, x23, L_beam)]
        vert_pts  = [(q1*overhang, 0.0), (q3*overhang, L_beam)]          # overhanging machine
        horiz_dist = [(q*np.tan(theta), x0, x1) for q, x0, x1 in vert_dist]
        horiz_pts  = [(P*np.tan(theta), x) for P, x in vert_pts]
    else:
        raise ValueError("DISTRIBUTION must be 'one' or 'two'")
else:
    raise ValueError('CASE must be "point" or "normal"')
vert_dist = vert_dist + [(load_beam['w'], 0.0, L_beam)]   # self-weight acts DOWN only

if LIFTING:     # uses the same same load as CASE, but it is scaled by the Dynamic Factor (DF)
    vert_pts   = [(P*DF, x) for P, x in vert_pts]
    vert_dist  = [(q*DF, x0, x1) for q, x0, x1 in vert_dist]
    horiz_pts  = [(P*DF, x) for P, x in horiz_pts]
    horiz_dist = [(q*DF, x0, x1) for q, x0, x1 in horiz_dist]
    Friction_force = u_static*F*DF        # recomputed (not *=) so re-running the cell doesn't compound DF
    print(f"{'-'*15}Forces on loading beam given lifing{'-'*15}")
else:
    Friction_force = u_static*F
    print(f"{'-'*15}Forces on loading beam without lifting{'-'*15}")


R_vert,  V_vert_arr,  M_vert_arr,  y_vert  = solve_beam(vert_pts,  vert_dist,  I_x)  # bends about x-axis (strong)
R_horiz, V_horiz_arr, M_horiz_arr, y_horiz = solve_beam(horiz_pts, horiz_dist, I_y)  # bends about y-axis (weak)

V_vert,  _        = peak(V_vert_arr);  M_vert,  xM_vert  = peak(M_vert_arr)
V_horiz, _        = peak(V_horiz_arr); M_horiz, xM_horiz = peak(M_horiz_arr)

print(f"F_y = {(F_vert if CASE == 'point' else F_y)/dist_forces:.0f} lb,  F_x = {F_x/dist_forces:.0f} lb,  N = {F:.0f} lb,  friction = {Friction_force:.0f} lb\n")
print(f"{'':12}{'R1':>9}{'R2':>9}{'R3':>9}{'R4':>9}{'|V|max':>10}{'|M|max':>12}")
for name, Rs, Vp, Mp, xM in [("Vertical", R_vert, V_vert, M_vert, xM_vert),
                             ("Horizontal", R_horiz, V_horiz, M_horiz, xM_horiz)]:
    print(f"{name:12}" + "".join(f"{r_:9.1f}" for r_ in Rs) + f"{Vp:10.0f}{Mp:12.0f}   (M at x = {xM:.1f} in)")

if PLOT:
    fig, axs = plt.subplots(2, 2, sharex=True, figsize=(12, 7))
    for col, (V, M, name, c) in enumerate([(V_vert_arr, M_vert_arr, "Vertical (strong axis)", "tab:blue"),
                                           (V_horiz_arr, M_horiz_arr, "Horizontal (weak axis)", "tab:orange")]):
        for row, arr in enumerate((V, M)):
            ax = axs[row, col]
            ax.fill_between(xs, arr, alpha=.3, color=c); ax.plot(xs, arr, color=c)
            ax.axhline(0, color="k", lw=.8)
            for s in ties: ax.axvline(s, color="gray", ls=":")
        axs[0, col].set_title(name); axs[1, col].set_xlabel("x along beam (in)")
    axs[0, 0].set_ylabel("V (lb)"); axs[1, 0].set_ylabel("M (lb*in)")
    fig.suptitle(f"{CASE} case: vertical R = {', '.join(f'{r_:.0f}' for r_ in R_vert)} lb;  "
                 f"horizontal R = {', '.join(f'{r_:.0f}' for r_ in R_horiz)} lb")
    plt.tight_layout(); plt.show()

#%%
#-------------------------Stress Calculations--------------------------
stress_axial       = Friction_force / A                    # friction along the beam
stress_bending_x   = M_vert / S_x                          # vertical load -> strong axis
stress_bending_y   = M_horiz / S_y                         # sideways load -> weak axis
stress_bending_max = stress_bending_x + stress_bending_y   # both peak at the same corner
stress_shear_vert  = V_vert  * Q_x / (I_x * 2*t)           # through the two side walls
stress_shear_horiz = V_horiz * Q_y / (I_y * 2*t)           # through top/bottom walls

F_x_used = F_x*DF/dist_forces                             # sideways load actually on the beam
F_y_used = (F_vert if CASE == "point" else F_y)*DF/dist_forces   # vertical load actually on the beam
if CASE == "point":
    T = F_x_used*(h/2) - F_y_used*(b/2)                    # lb*in, whole load at one corner
else:
    T = q1*DF*((b/2) - np.tan(theta)*(h/2)) * (L1/2)       # lb*in, spread load over half of section 1
stress_torsion = T / (2*A_m*t)                             # Bredt, thin closed tube

def show(label, stress, allow):
    print(f"{label:31}= {stress:6.0f} psi  |  FS = {allow/stress:.2f}")

show("Axial (friction)",              stress_axial,       Fy)
show("Bending, strong axis (x-axis)", stress_bending_x,   Fy)
show("Bending, weak axis (y-axis)",   stress_bending_y,   Fy)
show("Bending, maximum",              stress_bending_max, Fy)
show("Shear, vertical",               stress_shear_vert,  Fy_shear)
show("Shear, horizontal",             stress_shear_horiz, Fy_shear)
print(f"{'Torque T':31}= {T:6.0f} lb*in")
show("Torsional shear",               stress_torsion,     Fy_shear)

#-------------------------Deflection (Macaulay curve, beam on 4 ties)-------------------------
d_vert,  xd_vert  = peak(y_vert)
d_horiz, xd_horiz = peak(y_horiz)
print(f"\nDeflection, vertical   = {d_vert:.4f} in at x = {xd_vert:.1f} in  |  limit L/360 = {span_max/360:.3f} in")
print(f"Deflection, horizontal = {d_horiz:.4f} in at x = {xd_horiz:.1f} in")

#-------------------------Buckling-------------------------
# 1. Column buckling (AISC E3): friction push, weak axis, longest tie span, K = 1
slender = span_max / r_y
Fe  = np.pi**2 * E / slender**2
Fcr = 0.658**(Fy/Fe)*Fy if slender <= 4.71*np.sqrt(E/Fy) else 0.877*Fe
P_n = Fcr * A
print(f"\nColumn buckling:   KL/r = {slender:.1f}, Fe = {Fe:.0f} psi, Fcr = {Fcr:.0f} psi, "
      f"Pn = {P_n:.0f} lb  |  FS = {P_n/Friction_force:.1f}")

# 2. Local wall buckling (B4.1) and 3. shear buckling of the webs (G4, kv = 5)
lam_flange, lam_web, lam_shear = 1.12*np.sqrt(E/Fy), 2.42*np.sqrt(E/Fy), 1.10*np.sqrt(5*E/Fy)
print(f"Local buckling:    b/t = {b_t:.1f} < {lam_flange:.1f}: {b_t < lam_flange},  "
      f"h/t = {h_t:.1f} < {lam_web:.1f}: {h_t < lam_web}")
print(f"Shear buckling:    h/t = {h_t:.1f} < {lam_shear:.1f}: {h_t < lam_shear}")

# 4. Web local yielding under the concentrated force (J10.2), two webs
l_b = 2.0                                                  # in, assumed bearing length
R_n_web = 2 * Fy * t * (5*1.5*t + l_b)                     # k = 1.5t
P_web = F_y_used if CASE == "point" else max(abs(R_vert))   # abs: ties can go into tension with uplift
print(f"Web yielding:      Rn = {R_n_web:.0f} lb vs {P_web:.0f} lb  |  FS = {R_n_web/P_web:.1f}")

# 5. Lateral-torsional buckling (F7): does not apply if Lp > span
L_p = 0.13 * E * r_y * np.sqrt(J*A) / (Fy*Z_x)
print(f"Lateral-torsional: Lp = {L_p:.0f} in > span {span_max:.1f} in: {L_p > span_max} (does not apply)")

#-------------------------Von Mises & Tresca-------------------------
sigma = stress_axial + stress_bending_max                  # same sigma at both points (conservative)
header = f"\n{'-'*25}Von-Mises & Tresca{'-'*25}"
print(header)
for name, tau in {"Web (side walls)":    stress_shear_vert  + stress_torsion,
                  "Flange (top/bottom)": stress_shear_horiz + stress_torsion}.items():
    radius = np.hypot(sigma/2, tau)
    sigma_1, sigma_2 = sigma/2 + radius, sigma/2 - radius
    tresca    = max(abs(sigma_1 - sigma_2), abs(sigma_1), abs(sigma_2))
    von_mises = np.sqrt(sigma_1**2 - sigma_1*sigma_2 + sigma_2**2)
    #print(tresca, von_mises)
    print(f"{name}: tau = {tau:.0f} psi, sigma_1 = {sigma_1:.0f}, sigma_2 = {sigma_2:.0f} psi")
    print(f"   Tresca    = {tresca:.0f} psi  |  FS = {Fy/tresca:.2f}")
    print(f"   Von Mises = {von_mises:.0f} psi  |  FS = {Fy/von_mises:.2f}")
    print("-" * (len(header) - 1))

# %%
#-------------------------Tipping + Slipping Calculations-------------------------

#-------------------------Human Variables-------------------------
human_height = 70 #in           #average hight of a man (5'10")
human_weight = 200              #lb, average weight of a college man (180 lb)
lean_angle = np.radians(20)     #deg, upper limit of the lean angle majority of people make (5<x<20)
lean_force_static = ((.56*human_height)/(.82*human_height)) * human_weight * np.tan(lean_angle)  #lb, force required to push a man over at a given lean angle
d_stop = 8 #in                  #stopping distance of a human hitting a wall
lean_force_kinetic = ((human_weight * human_height)*(1-np.cos(lean_angle))) / d_stop
avg_push_force = 60 #lb         #This push force accounts for the average person attempting to push without bracing of any sorts
max_push_force = 160 #lb        #Max force of a person attempting to push the machine
push_force = [avg_push_force, max_push_force]
lean_force = [lean_force_static, lean_force_kinetic]
#-------------------------Cradle only: Pushing and slipping-------------------------
F_push_top_cradle = (w_tbm_lb*(d_opening/2))/d_in  #lb        #worst case: pushed from the side at the top of the cradle
F_push_mid_cradle = (w_tbm_lb*(d_opening/2))/(d_in/2)  #lb    #worst case: pushed from the side at the mid-height of the cradle
print(f"{'-'*25}Cradle pushing{'-'*25}")
type_push = ['without', 'with']
type_trying = ['(not trying)', '(trying)']
x = 0
for push in push_force:
    print(f"Force required to push the TBM out of the cradle with a force of {push}lb from:")
    print(f"   The top-most part of the TBM:  {F_push_top_cradle:.1f} lb | FS = {F_push_top_cradle/push:.2f}")
    print(f"   The mid-height of the TBM:     {F_push_mid_cradle:.1f} lb | FS = {F_push_mid_cradle/push:.2f}")
    print(f"This run uses the average push force of a human", type_push[x], "bracing", type_trying[x])
    print(f"{'-'*75}")
    x += 1
    #print("Scenario 1 assumes that the person pushing as a perfect grip at the top of the TBM (which should never be the case due to sliding/friction)")
    #print("Scenario 2 assumes that the person pushes perpendicularly at the mid-point")

#-------------------------Spin check: TBM turning about its own axis-------------------------
# Friction at the two contacts (each a distance r from the TBM axis) resists the spin.
# Resisting torque = u * sum(N) * r; push torque = P * r  ->  r cancels: F_spin = u * sum(N)
u_liner = u_static                                   # change to the liner's friction once chosen (lower = worse here)
N_total = F/np.cos(theta)                            # lb, sum of the two contact forces (each (W/2)/cos(theta))
F_spin  = u_liner*N_total                            # lb, tangential push at the TBM surface needed to spin it
T_spin  = F_spin*r                                   # lb*in, torque needed to spin it (compare to a wrench torque)
wrench_force, wrench_arm = max_push_force, 18.0      # lb, in: hand force and distance from the TBM axis to the hand
T_wrench = wrench_force*wrench_arm
print(f"\n{'-'*25}Spin check (u = {u_liner}){'-'*25}")
print(f"Push at the TBM surface: needs {F_spin:.1f} lb vs {max_push_force} lb push  |  FS = {F_spin/max_push_force:.2f}")
print(f"Wrench torque:           needs {T_spin:.0f} lb*in vs {T_wrench:.0f} lb*in  |  FS = {T_spin/T_wrench:.2f}")

#------------------------Cardle + Table: tipping and slipping--------------------
w_table_kg = 252.5 #kg                #weight of table
w_table_lb = w_table_kg*2.20462 #lb   #weight of table (556.7 lb)
width_table_legs = 24.25 #in          #wight from inside to inside of wheels (28.4in outside to outside)
height_table = 33.25 #in              #height of table            
F_tip_top_table = ((w_tbm_lb + w_cradle_lb + w_table_lb)*(width_table_legs/2)) / (height_table + 4 + d_in)
F_tip_mid_table = ((w_tbm_lb + w_cradle_lb + w_table_lb)*(width_table_legs/2)) / (height_table + 4 + r)

print(f"\n{'-'*25}Cardle + Table: tipping and slipping{'-'*25}")
type_lean = ('static', 'kinetic')
x = 0
for lean in lean_force:
    print(f"Force required to tip the table from", type_lean[x], "leaning from:")
    print(f"   The top-most part of the TBM ({(height_table + 4 + d_in):.1f}in):  {F_tip_top_table:.1f} lb | FS = {(F_tip_top_table/lean):.2f}")
    print(f"   The mid-height of the TBM ({(height_table + 4 + r):.1f}in):     {F_tip_mid_table:.1f} lb | FS = {(F_tip_mid_table/lean):.2f}")
    print(f"{'-'*75}")
    x += 1


# %%
#-------------------------Lifting: Ties and Side Tubes--------------------
#load path: TBM -> load beam (solved above in cell #2) -> ties -> side HSS tubes -> 2 straps
#Results kept for your own stress cell:
#   load beam : R_vert, V_vert_arr, M_vert_arr, y_vert   (from cell #2, on xs)
#   ties      : tie_res[i]["R"], ["x"], ["V"], ["M"], ["y"]   (i = 0..3)
#   side tubes: side_res["right"] / side_res["left"] with the same keys
#   straps    : strap_F
if LIFTING:
    # ---- Inputs ----
    straps_z = [3.0, 85.5]          # in, strap centres along the cradle (change depending on true location)
    x_load_tube = d_tube + load_beam['b']/2                  # in, load-beam centre from the cradle centreline
    x_side_tube = 13.0                 # in, side-tube centre from the cradle centreline
    L_tie_beam = 28.0                 # in, tie beam length (-14 to +14)

    # ---- General Macaulay solver: any supports, any length, any section ----
    def solve_general(supports, length, pts, dist, I_used, npts=2001):
        n = len(supports)
        A_mat = [[float(mac(s, si, 3)) for si in supports] + [s, 1.0] for s in supports]
        rhs   = [float(loads_term(s, pts, dist, 3)) for s in supports]
        A_mat += [[1.0]*n + [0, 0], list(supports) + [0, 0]]
        rhs   += [sum(P for P, _ in pts) + sum(q*(x1-x0) for q, x0, x1 in dist),
                  sum(P*s for P, s in pts) + sum(q*(x1-x0)*(x0+x1)/2 for q, x0, x1 in dist)]
        *R, C1, C2 = np.linalg.solve(np.array(A_mat), np.array(rhs))
        x = np.linspace(0, length, npts)
        f = lambda k: sum(Ri*mac(x, s, k) for Ri, s in zip(R, supports)) - loads_term(x, pts, dist, k)
        return dict(R=np.array(R), x=x, V=f(0), M=f(1), y=(f(3) + C1*x + C2)/(E*I_used))

    # ---- Load-beam reactions into the ties ----
    if DISTRIBUTION == "one":
        R_loaded_right = R_vert                                                     # beam carrying the TBM
        R_loaded_left, *_ = solve_beam([], [(load_beam['w']*DF, 0.0, L_beam)], I_x)         # other beam, self-weight only
    elif DISTRIBUTION == "two":
        R_loaded_right = R_vert                                                   # right side beam carrying the TBM
        R_loaded_left = R_vert                                                    # left side beam carrying the TBM
    else:
        raise ValueError("DISTRIBUTION must be 'one' or 'two'")

    # ---- Ties: supported by the side tubes at +/- x_side, loaded at +/- x_load ----
    c_ = L_tie_beam/2                                                          # tie coordinate u = x + 14
    tie_res = []
    for i in range(4):
        pts = [(R_loaded_right[i], c_ + x_load_tube), (R_loaded_left[i], c_ - x_load_tube)]
        tie_res.append(solve_general([c_ - x_side_tube, c_ + x_side_tube], L_tie_beam, pts,
                                     [(tie_sec["w"]*DF, 0.0, L_tie_beam)], tie_sec["I_x"]))
    side_loads = {"right": [r["R"][1] for r in tie_res],                  # side tube by the loaded beam
                  "left":  [r["R"][0] for r in tie_res]}

    # ---- Side tubes: supported by the straps, loaded by the ties ----
    w_members = 2*L_beam*load_beam['w'] + 4*L_tie_beam*tie_sec["w"] + 2*L_beam*side_sec["w"]
    w_rest    = max(w_cradle_lb - w_members, 0.0)                         # ribs, guide tubes, etc.
    q_side    = (side_sec["w"] + w_rest/(2*L_beam))*DF
    side_res  = {k: solve_general(straps_z, L_beam, list(zip(v, ties)), [(q_side, 0.0, L_beam)],
                                  side_sec["I_x"]) for k, v in side_loads.items()}
    strap_F   = side_res["right"]["R"] + side_res["left"]["R"]

    # ---- Forces ----
    print(f"\n{'-'*25}Lifting (CASE = {CASE}, DF = {DF:.2f}){'-'*25}")
    for i, tr in enumerate(tie_res, 1):
        print(f"Tie {i}: into side tubes  right = {tr['R'][1]:6.1f} lb,  left = {tr['R'][0]:6.1f} lb")
    print('-'*80)
    for j, z in enumerate(straps_z):
        print(f"Strap at z = {z:4.1f} in: total {strap_F[j]:6.1f} lb  "
              f"(right leg T = {side_res['right']['R'][j]:.1f} lb, left leg T = {side_res['left']['R'][j]:.1f} lb, "
              f"inward squeeze = T)")
    print(f"Sum of strap forces = {strap_F.sum():.1f} lb\n")
    print('-'*80)

    # ---- Max shear and moment for each beam ----
    def vm_peaks(res):
        iV = np.argmax(abs(res["V"])); iM = np.argmax(abs(res["M"]))
        return abs(res["V"][iV]), res["x"][iV], abs(res["M"][iM]), res["x"][iM]

    print(f"{'Beam':22}{'|V|max (lb)':>12}{'at x (in)':>11}{'|M|max (lb*in)':>16}{'at x (in)':>11}")
    beams_out = [("Load beam (loaded)", dict(x=xs, V=V_vert_arr, M=M_vert_arr))]
    beams_out += [(f"Tie {i+1}", tr) for i, tr in enumerate(tie_res)]
    beams_out += [(f"Side tube ({k})", side_res[k]) for k in ("right", "left")]
    for nm, res in beams_out:
        Vm, xV, Mm, xM = vm_peaks(res)
        print(f"{nm:22}{Vm:12.1f}{xV:11.1f}{Mm:16.1f}{xM:11.1f}")
    print('-'*80)

    # ---- Level hang: where the spreader's lift point must be ----
    # Uses the REAL weight layout (75/10/15 over the machine), not the point-load case.
    # z is measured from the front end of the beams, like everything else.
    z_cradle_cg = L_beam/2                       # in, cradle CG along z (replace with Fusion's Center of Mass)
    z0 = -overhang                               # machine starts this far in front of the beams
    z_tbm_cg = (0.75*(z0 + L1/2) + 0.10*(z0 + L1 + L2/2) + 0.15*(z0 + L1 + L2 + L3/2))
    z_cg = (w_tbm_lb*z_tbm_cg + w_cradle_lb*z_cradle_cg)/(w_tbm_lb + w_cradle_lb)
    s1, s2 = straps_z
    W_lift = (w_tbm_lb + w_cradle_lb)*DF
    F_s1 = W_lift*(s2 - z_cg)/(s2 - s1)          # strap loads when the cradle hangs level
    F_s2 = W_lift*(z_cg - s1)/(s2 - s1)
    print(f"Level hang: TBM CG at z = {z_tbm_cg:.1f} in, cradle CG at z = {z_cradle_cg:.1f} in, combined CG at z = {z_cg:.1f} in")
    print(f"   Spreader lift point must sit over z = {z_cg:.1f} in: {z_cg - s1:.1f} in from the front strap, "
          f"{s2 - z_cg:.1f} in from the back strap (not the midpoint, {(s1+s2)/2:.1f} in)")
    print(f"   Strap loads when level: front = {F_s1:.0f} lb ({F_s1/W_lift:.0%}), back = {F_s2:.0f} lb ({F_s2/W_lift:.0%})")
    if not (s1 < z_cg < s2):
        print("   WARNING: combined CG is outside the straps; the cradle cannot hang level")
    print('-'*80)

    # ---- Plots: rows = load beam, ties, side tubes; columns = V, M, deflection ----
    fig, axs = plt.subplots(3, 3, figsize=(14, 10))
    rows = [("Load beam", [(dict(x=xs, V=V_vert_arr, M=M_vert_arr, y=y_vert), "loaded beam")], ties, "z (in)"),
            ("Tie", [(r, f"tie {i+1}") for i, r in enumerate(tie_res)], [c_ - x_side_tube, c_ + x_side_tube], "u = x + 14 (in)"),
            ("Side tube", [(side_res["right"], "right"), (side_res["left"], "left")], straps_z, "z (in)")]
    for rI, (title, results, sup, xl) in enumerate(rows):
        for cI, (key, lab) in enumerate([("V", "V (lb)"), ("M", "M (lb*in)"), ("y", "deflection (in)")]):
            ax = axs[rI, cI]
            for res, nm in results:
                ax.plot(res["x"], res[key], label=nm)
            ax.axhline(0, color="k", lw=.8)
            for s_ in sup: ax.axvline(s_, color="gray", ls=":")
            ax.set_title(f"{title}: {lab.split(' ')[0]}"); ax.set_xlabel(xl); ax.set_ylabel(lab)
        axs[rI, 0].legend(fontsize=8)
    fig.suptitle(f"Lifting, CASE = {CASE}, DF = {DF:.2f} (dotted lines = supports)")
    plt.tight_layout(); plt.show()

# %%
#-------------------------Stress Calculations: Lifting (ties and side tubes)--------------------------
# Same checks as the load-beam stress cell, run once per member.
# Everything is inside lifting_checks(), so A, t, I_x, w_self ... from cell #1 are NOT overwritten.
if LIFTING:
    # Sideways: the strap's bottom run squeezes each side tube inward by T at the strap.
    # The ties hold the side tube sideways -> weak-axis bending in the side tube, compression in the ties.
    squeeze = {k: solve_general(ties, L_beam, list(zip(side_res[k]["R"], straps_z)), [], side_sec["I_y"])
               for k in ("right", "left")}
    tie_axial = np.maximum(abs(squeeze["right"]["R"]), abs(squeeze["left"]["R"]))   # lb, compression per tie

    def lifting_checks(name, beam, vert, horiz, P_axial, span, P_web):
        """vert/horiz: solver results (dict with x, V, M, y). P_axial: compression (lb).
        span: unbraced length (in). P_web: largest concentrated load on the member (lb)."""
        def peak(res, key):
            i = np.argmax(abs(res[key])); return abs(res[key][i]), res["x"][i]
        zero = dict(x=vert["x"], V=0*vert["x"], M=0*vert["x"], y=0*vert["x"])
        horiz = horiz if horiz is not None else zero

        #------------------------Section--------------------------
        A = beam["A"] #in^2                       #area per AISC HSS tables
        t = beam["t"] #in                         #design wall thickness per AISC HSS tables
        h = beam["h"] #in                         #height
        b = beam["b"] #in                         #width
        I_x, Z_x, S_x, r_x = beam["I_x"], beam["Z_x"], beam["S_x"], beam["r_x"]   #strong axis: in^4, in^3, in^3, in
        I_y, Z_y, S_y, r_y = beam["I_y"], beam["Z_y"], beam["S_y"], beam["r_y"]   #weak axis:   in^4, in^3, in^3, in
        J = 2*t*(b-t)**2*(h-t)**2/((b-t)+(h-t))   #in^4, torsional constant (thin closed tube)

        b_t = (b - 3*t)/t                         #flange flat-width ratio
        h_t = (h - 3*t)/t                         #web flat-width ratio
        Q_x = (b*t)*((h-t)/2) + t*((h/2)-t)**2    #in^3, first moment for vertical shear
        Q_y = (h*t)*((b-t)/2) + t*((b/2)-t)**2    #in^3, first moment for sideways shear
        A_m = (b-t)*(h-t) #in^2                   #area enclosed by wall centreline (torsion)

        M_vert,  _ = peak(vert, "M");  V_vert,  _ = peak(vert, "V")
        M_horiz, _ = peak(horiz, "M"); V_horiz, _ = peak(horiz, "V")
        print(f"\n{'='*25}{name}: {[k for k, v in SECTIONS.items() if v is beam][0]}{'='*25}")

        #-------------------------Stress Calculations--------------------------
        stress_axial       = P_axial / A                           # strap squeeze (compression)
        stress_bending_x   = M_vert / S_x                          # vertical load -> strong axis
        stress_bending_y   = M_horiz / S_y                         # squeeze -> weak axis
        stress_bending_max = stress_bending_x + stress_bending_y   # both peak at the same corner
        stress_shear_vert  = V_vert  * Q_x / (I_x * 2*t)           # through the two side walls
        stress_shear_horiz = V_horiz * Q_y / (I_y * 2*t)           # through top/bottom walls
        T = 0.0                                                    # lb*in, loads pass through the tube centres
        stress_torsion = T / (2*A_m*t)                             # Bredt, thin closed tube

        def show(label, stress, allow):
            print(f"{label:31}= {stress:6.0f} psi  |  FS = {allow/stress:.2f}" if stress > 0 else f"{label:31}=      0 psi")

        show("Axial (strap squeeze)",         stress_axial,       Fy)
        show("Bending, strong axis (x-axis)", stress_bending_x,   Fy)
        show("Bending, weak axis (y-axis)",   stress_bending_y,   Fy)
        show("Bending, maximum",              stress_bending_max, Fy)
        show("Shear, vertical",               stress_shear_vert,  Fy_shear)
        show("Shear, horizontal",             stress_shear_horiz, Fy_shear)
        print(f"{'Torque T':31}= {T:6.0f} lb*in")
        show("Torsional shear",               stress_torsion,     Fy_shear)

        #-------------------------Deflection (Macaulay curve)-------------------------
        d_vert,  xd_vert  = peak(vert, "y")
        d_horiz, xd_horiz = peak(horiz, "y")
        print(f"\nDeflection, vertical   = {d_vert:.4f} in ({d_vert*25.4:.2f} mm) at x = {xd_vert:.1f} in  |  limit 2 mm")
        print(f"Deflection, horizontal = {d_horiz:.4f} in ({d_horiz*25.4:.2f} mm) at x = {xd_horiz:.1f} in")

        #-------------------------Buckling-------------------------
        # 1. Column buckling (AISC E3): squeeze compression, weak axis, unbraced span, K = 1
        slender = span / r_y
        Fe  = np.pi**2 * E / slender**2
        Fcr = 0.658**(Fy/Fe)*Fy if slender <= 4.71*np.sqrt(E/Fy) else 0.877*Fe
        P_n = Fcr * A
        if P_axial > 0:
            print(f"\nColumn buckling:   KL/r = {slender:.1f}, Fe = {Fe:.0f} psi, Fcr = {Fcr:.0f} psi, "
                  f"Pn = {P_n:.0f} lb  |  FS = {P_n/P_axial:.1f}")
        else:
            print("\nColumn buckling:   no axial compression")

        # 2. Local wall buckling (B4.1) and 3. shear buckling of the webs (G4, kv = 5)
        lam_flange, lam_web, lam_shear = 1.12*np.sqrt(E/Fy), 2.42*np.sqrt(E/Fy), 1.10*np.sqrt(5*E/Fy)
        print(f"Local buckling:    b/t = {b_t:.1f} < {lam_flange:.1f}: {b_t < lam_flange},  "
              f"h/t = {h_t:.1f} < {lam_web:.1f}: {h_t < lam_web}")
        print(f"Shear buckling:    h/t = {h_t:.1f} < {lam_shear:.1f}: {h_t < lam_shear}")

        # 4. Web local yielding under the concentrated force (J10.2), two webs
        l_b = 2.0                                                  # in, assumed bearing length
        R_n_web = 2 * Fy * t * (5*1.5*t + l_b)                     # k = 1.5t
        print(f"Web yielding:      Rn = {R_n_web:.0f} lb vs {P_web:.0f} lb  |  FS = {R_n_web/P_web:.1f}")

        # 5. Lateral-torsional buckling (F7): does not apply if Lp > span
        L_p = 0.13 * E * r_y * np.sqrt(J*A) / (Fy*Z_x)
        print(f"Lateral-torsional: Lp = {L_p:.0f} in > span {span:.1f} in: {L_p > span} (does not apply)")

        #-------------------------Von Mises & Tresca-------------------------
        sigma = stress_axial + stress_bending_max                  # same sigma at both points (conservative)
        header = f"\n{'-'*25}Von-Mises & Tresca{'-'*25}"
        print(header)
        for part, tau in {"Web (side walls)":    stress_shear_vert  + stress_torsion,
                          "Flange (top/bottom)": stress_shear_horiz + stress_torsion}.items():
            radius = np.hypot(sigma/2, tau)
            sigma_1, sigma_2 = sigma/2 + radius, sigma/2 - radius
            tresca    = max(abs(sigma_1 - sigma_2), abs(sigma_1), abs(sigma_2))
            von_mises = np.sqrt(sigma_1**2 - sigma_1*sigma_2 + sigma_2**2)
            print(f"{part}: tau = {tau:.0f} psi, sigma_1 = {sigma_1:.0f}, sigma_2 = {sigma_2:.0f} psi")
            print(f"   Tresca    = {tresca:.0f} psi  |  FS = {Fy/tresca:.2f}")
            print(f"   Von Mises = {von_mises:.0f} psi  |  FS = {Fy/von_mises:.2f}")
            print("-" * (len(header) - 1))

    # ---- Worst tie and worst side tube ----
    k_tie  = max(range(4), key=lambda i: np.max(abs(tie_res[i]["M"])))
    k_side = max(("right", "left"), key=lambda k: np.max(abs(side_res[k]["M"])))

    lifting_checks(f"Tie {k_tie+1}", tie_sec, tie_res[k_tie], None,
                   P_axial=tie_axial[k_tie], span=2*x_side_tube,
                   P_web=max(abs(R_loaded_right[k_tie]), abs(R_loaded_left[k_tie])))
    lifting_checks(f"Side tube ({k_side})", side_sec, side_res[k_side], squeeze[k_side],
                   P_axial=0.0, span=max(np.diff(straps_z)),
                   P_web=max(np.max(abs(side_res[k_side]["R"])), max(abs(np.array(side_loads[k_side])))))

    #-------------------------Weld checks (fillet welds, treated as lines)-------------------------
    # Each weld is checked like a glue line: force per inch of weld vs strength per inch of weld.
    # Weld metal:  q_n = 0.6*F_EXX * 0.707*w        (AISC J2.4, throat = 0.707 x leg size w)
    # Base metal:  q_n = 0.6*Fu * t                 (shear rupture of the tube wall next to the weld, J4.2)
    # The weaker of the two governs.  FS = q_n / q_applied  (same idea as your other FS values)
    def weld_check(name, P, L_weld, w, t_base, M=0.0, S_w=None):
        """P: force through the joint (lb). L_weld: total weld length (in). w: fillet leg size (in).
        M, S_w: moment on the joint (lb*in) and weld-line section modulus (in^2), if any."""
        q = P/L_weld + (M/S_w if M and S_w else 0.0)             # lb/in on the weld
        q_weld = 0.6*F_EXX*0.707*w                                 # lb/in, weld metal
        q_base = 0.6*Fu*t_base                                     # lb/in, tube wall
        q_n = min(q_weld, q_base)
        gov = "weld metal" if q_weld < q_base else "tube wall"
        print(f"{name:34} q = {q:6.0f} lb/in vs {q_n:6.0f} lb/in ({gov})  |  FS = {q_n/q:.1f}")

    w_fillet = 1/8                                   # in, fillet leg size (<= the thinner wall)
    print(f"\n{'-'*25}Weld checks (fillet {w_fillet} in, E{F_EXX//1000}){'-'*25}")
    # 1. Tie hanging from the side tube (lifted): tension = tie end reaction; weld on 2 sides of the 2x2 contact
    P_tie_end = max(max(abs(np.array(side_loads["right"]))), max(abs(np.array(side_loads["left"]))))
    weld_check("Tie to side tube (tension)", P_tie_end, L_weld=2*2.0, w=w_fillet,
               t_base=min(tie_sec["t"], side_sec["t"]))
    # 2. Load beam on the tie (table and lifted): bearing, but the weld must hold if the beam lifts off
    P_lb_tie = max(abs(np.array(R_loaded_right)))
    weld_check("Load beam to tie (full reaction)", P_lb_tie, L_weld=2*2.0, w=w_fillet,
               t_base=min(t, tie_sec["t"]))
    # 3. Strap squeeze pushing the tie (compression through the joint, sideways shear on the weld)
    weld_check("Tie to side tube (squeeze shear)", max(tie_axial), L_weld=2*2.0, w=w_fillet,
               t_base=min(tie_sec["t"], side_sec["t"]))
# %%