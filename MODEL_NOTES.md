# Final model specification

## Reaction and feed basis
N2 + 3 H2 <-> 2 NH3. Calculations use a feed basis of 1 mol N2 and 3 mol H2, with no NH3 initially. The reaction extent is xi (mol reaction); NH3 produced is 2 xi and single-pass nitrogen conversion is 100 xi percent.

## Equilibrium model
The equilibrium constant is dimensionless and uses the 1 bar standard state. The reaction quotient is calculated from ideal-gas partial pressures. Temperature dependence uses the van't Hoff relation with a constant reaction heat-capacity change (Kirchhoff correction):

- Delta Cp = 2 Cp,NH3 - Cp,N2 - 3 Cp,H2
- Delta H(T) = Delta H(298.15 K) + Delta Cp (T - 298.15 K)
- Delta S(T) = Delta S(298.15 K) + Delta Cp ln(T / 298.15 K)
- ln Kp = Delta S(T)/R - Delta H(T)/(R T)

The equilibrium extent is obtained numerically from Qp(xi,P)=Kp(T).

## Kinetics
A simplified approach-to-equilibrium expression is used:

xi_out = xi_eq [1 - exp(-k tau)]
k = A_eff exp[-Ea_eff/(R T)]

This is a phenomenological approximation, not an elementary ammonia synthesis rate law. A_eff and Ea_eff are illustrative effective parameters and are not experimentally fitted.

## Energy estimate
- Ideal isothermal reversible compression: W = n_total R T_in ln(P/P_in)
- Sensible feed heating: Q = sum(n_i Cp_i) (T - T_in)
- Specific energy: (W + Q) / n_NH3, converted to kJ/mol NH3

No heat recovery, compressor inefficiency, catalyst-bed pressure drop, recycle loop, purge, cooling duty, or detailed equipment model is included.

## Scope and limitations
The model assumes ideal-gas behavior even at elevated pressure, constant heat capacities, constant standard reaction enthalpy/entropy reference values with a constant-Delta-Cp correction, and a simplified kinetic approach-to-equilibrium relation. It is an educational numerical model for comparing trends, not a validated industrial process simulator or a design basis. A Pareto solution at the upper pressure bound only indicates that the selected grid favours the edge of the tested range; it does not establish a physical or industrial optimum.
