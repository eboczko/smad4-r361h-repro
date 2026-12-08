# cap_s1_view_20261024.pml  --  capmatinib at the S1 interface pocket
# Load a frame extracted from the CAP_S1 trajectory (see the gmx trjconv command in chat).
#   interactive:  pymol cap_s1_view_20261024.pml
#   headless png: pymol -cq cap_s1_view_20261024.pml   (uncomment the ray/png lines at the bottom)

load /home/rad/Desktop/claude_out/cap_s1_100ns.pdb, cap_s1
bg_color white
hide everything

# protein as a translucent cartoon
show cartoon, polymer
color grey70, polymer
set cartoon_transparency, 0.35

# the ligand
select lig, resn CAP
show sticks, lig
color yellow, lig and elem C
color red,    lig and elem O
color blue,   lig and elem N

# residues actually contacting capmatinib (<= 4 A), shown as sticks + labelled
select pocket, byres (polymer within 4.0 of lig)
show sticks, pocket
color cyan, pocket and elem C
hide sticks, pocket and (name C+N+O and not resn PRO)   # keep side chains tidy
set label_size, 14
set label_color, black
label pocket and name CA, "%s%s" % (resn, resi)

# polar contacts (H-bonds/salt bridges) between ligand and pocket
distance hb, lig, pocket, 3.6, mode=2
color hotpink, hb

orient lig
zoom lig, 7
set ray_shadows, 0
set ray_opaque_background, 0

# headless render (pymol -cq): ray-trace + save PNG
set opaque_background, 1
ray 1600, 1200
png /home/rad/Desktop/claude_out/cap_s1_pocket.png, dpi=150
