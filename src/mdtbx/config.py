# thermodynamics
GAS_CONSTANT_KJ = 0.00831446261815324  # kJ/(mol K)

# tleap settings
SYSTEM_NAME = "SYS"
AVOGADRO_CONST = 6.022  # 10**23 mol^-1

# gaussian setting
# ref: https://qiita.com/Ag_smith/items/430e9efb32a855d4c511
GAUSSIAN_CMD = "g16"
STRUCTURE_OPTIMIZATION = "#p opt=(tight) scf=qc b3lyp/6-31+g(d,p)"
SINGLE_POINT_CALCULATION = "#p hf/6-31g(d) pop=mk iop(6/33=2,6/42=6) scf=tight"
