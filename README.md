# Heat-Transfer

## Textbooks

Fundamentals of Heat and Mass Transfer, 8th Edition (2020) Bergman, Lavine, Incropera, & DeWitt (“BLID-8”), ISBN: 978-1-119-72248-9, Wiley

## Table of Contents

- [Part A: Process Dynamics & Reactor Energy Balances (Sections 1–6)](#part-a-process-dynamics--reactor-energy-balances-sections-16)
- [Part B: Heat Transfer — Equations and Engineering Examples (Sections 1–9)](#part-b-heat-transfer--equations-and-engineering-examples-sections-19)

---

## Part A: Process Dynamics & Reactor Energy Balances (Sections 1–6)

## 1. Heat transfer and energy balances

Heat transfer describes the transport of thermal energy driven by a temperature difference. Process dynamics describes how energy accumulation changes the temperature of a system over time. Combining these two concepts produces the differential equations used to model reactors, cooling jackets, heat exchangers, and temperature sensors.

Throughout this README, heat transfer rates are denoted by Q (in watts), and thermal conductivity is denoted by k_th to distinguish it from a chemical reaction rate constant.

### 1.1 First law for an open control volume

Neglecting kinetic and potential energy changes, the general energy balance is

$$
\frac{dE_{\mathrm{CV}}}{dt}
=\sum_{\mathrm{in}}\dot m_i h_i
-\sum_{\mathrm{out}}\dot m_o h_o
+Q_{\mathrm{net}}+\dot W_{\mathrm{in}}.
$$

Here, the stream enthalpies include flow work. Heat and shaft work entering the control volume are positive. In a reacting system, reaction enthalpy may be included in the thermodynamic enthalpies or handled explicitly as a reaction heat source in a sensible-energy balance. These two approaches must not be double counted.

For a well-mixed, constant-property, single-phase liquid, a common temperature-form model is

$$
\rho VC_p\frac{dT}{dt}
=\sum_{\mathrm{in}}\dot m_i C_p(T_i-T)
+Q_{\mathrm{transfer}}
+Q_{\mathrm{rxn}}
+Q_{\mathrm{heater}}
+\dot W_{\mathrm{shaft,in}}.
$$

This assumes constant density and common specific heat, negligible pressure effects, and outlet streams at the bulk temperature. Each term has units of watts (J/s).

### 1.2 Thermal capacitance — energy storage

The thermal capacitance of a lumped body is

$$
C_{\mathrm{th}}=mC_p=\rho VC_p.
$$

$$
[C_{\mathrm{th}}]
=\mathrm{kg}\frac{\mathrm J}{\mathrm{kg\,K}}
=\frac{\mathrm J}{\mathrm K}.
$$

It represents the energy required to raise the system temperature by one kelvin. For constant heat capacity, sensible-energy accumulation is

$$
\frac{dE_{\mathrm{sens}}}{dt}
=C_{\mathrm{th}}\frac{dT}{dt}.
$$

A large thermal capacitance produces a slower temperature change for a given net heat input. Thermal capacitance is appropriate when the object can be described by a spatially uniform temperature (lumped-capacitance approximation). For a conduction-dominated solid, a small Biot number (typically below 0.1) supports this assumption. For liquids, adequate mixing can justify it.

| System | Thermal capacitance |
| --- | --- |
| Solid | Mass × specific heat |
| Liquid tank | Density × volume × specific heat |
| Closed rigid ideal-gas vessel | Mass × constant-volume specific heat |
| Composite body at one uniform temperature | Sum of the individual thermal capacitances |

A closed, rigid ideal gas uses C_v rather than C_p in its internal-energy accumulation. An open compressible-gas system requires a mass and energy balance appropriate to its pressure and temperature dynamics.

### 1.3 Energy transport by material flow

A flowing stream transports enthalpy. With a common specific heat and reference temperature T_ref,

$$
h(T)-h(T_{\mathrm{ref}})=C_p(T-T_{\mathrm{ref}}).
$$

For a perfectly mixed liquid tank of constant volume, a single inlet and outlet have equal flow rates and the outlet temperature equals the tank temperature:

$$
\begin{aligned}
Q_{\mathrm{flow}}
&=\dot m C_p(T_{\mathrm{in}}-T)\\
&=\rho FC_p(T_{\mathrm{in}}-T).
\end{aligned}
$$

Here, F is the volumetric flow rate in m³/s, rho is the liquid density in kg/m³, and C_p is the specific heat in J/(kg K).

This term is **enthalpy transport by bulk fluid flow** (advection). Surface convection, discussed below, transfers heat across the thermal boundary layer between a fluid and a wall. Both belong in a jacketed reactor energy balance, but describe different physical mechanisms.

### 1.4 Variable-volume liquid tank

If the volume varies, the sensible-energy balance contains a product derivative. Define temperature relative to a fixed reference if needed.

$$
\frac{d(\rho VC_pT)}{dt}
=\rho VC_p\frac{dT}{dt}+\rho C_pT\frac{dV}{dt}.
$$

For constant density, the overall mass balance is

$$
\rho\frac{dV}{dt}=\dot m_{\mathrm{in}}-\dot m_{\mathrm{out}}.
$$

The sensible-energy equation is

$$
\rho VC_p\frac{dT}{dt}+\rho C_pT\frac{dV}{dt}
=\dot m_{\mathrm{in}}C_pT_{\mathrm{in}}
-\dot m_{\mathrm{out}}C_pT+Q_{\mathrm{net}}.
$$

Substituting the mass balance cancels the volume derivative and outlet term, giving

$$
\boxed{
\rho VC_p\frac{dT}{dt}
=\dot m_{\mathrm{in}}C_p(T_{\mathrm{in}}-T)+Q_{\mathrm{net}}
}.
$$

The volume may still be a dynamic state. It remains in the thermal capacitance, and must be calculated from the volume balance.

## 2. Conduction — Fourier's law

<img width="2048" height="1536" alt="image" src="https://github.com/user-attachments/assets/b249641d-5721-475b-8945-df7dcfb01767" />
<img width="575" height="326" alt="Screenshot 2026-12-16 at 12 21 21 AM" src="https://github.com/user-attachments/assets/39e6d768-965f-4239-b480-2feec79913b2" />


Conduction transfers energy through molecular interactions, lattice vibrations, and, in metals, mobile electrons. It can occur in solids and stationary fluids. A temperature gradient is the driving force.

### 2.1 Heat flux and heat transfer rate

Fourier's law in vector form is

$$
\mathbf q''=-k_{\mathrm{th}}\nabla T.
$$

For one-dimensional conduction normal to a plane wall,

$$
q_x''=-k_{\mathrm{th}}\frac{dT}{dx},
\qquad Q_x=Aq_x''.
$$

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| q'' | Heat flux | W/m² |
| Q | Heat transfer rate | W |
| k_th | Thermal conductivity | W/(m K) |
| dT/dx | Spatial temperature gradient | K/m |
| A | Cross-sectional area normal to heat flow | m² |

The negative sign indicates that heat flows in the direction of decreasing temperature. Thermal conductivity is a material property; larger conductivity allows greater heat flux under the same temperature gradient.

### 2.2 Steady conduction through a plane wall

Consider a wall of thickness L and constant cross-sectional area A. Let its hot-side temperature be T_1 at x = 0 and its cold-side temperature be T_2 at x = L.

~~~text
Hot side       Solid wall (k_th)        Cold side
 T1    |-------------------------------|    T2
 x=0                 Q --->               x=L
~~~

Assume constant conductivity, steady one-dimensional heat transfer, and no internal generation. The heat rate is constant throughout the wall.

$$
Q=-k_{\mathrm{th}}A\frac{dT}{dx}.
$$

Integrate across the wall:

$$
\int_{T_1}^{T_2}dT
=-\frac{Q}{k_{\mathrm{th}}A}\int_0^L dx.
$$

$$
T_2-T_1=-\frac{QL}{k_{\mathrm{th}}A}.
$$

Therefore,

$$
\boxed{Q=\frac{k_{\mathrm{th}}A}{L}(T_1-T_2)}.
$$

The thermal resistance of the plane wall is

$$
\boxed{R_{\mathrm{cond}}=\frac{L}{k_{\mathrm{th}}A}}.
$$

Thicker walls increase the resistance. Greater conductivity and larger area decrease it. Insulation uses a relatively low conductivity to reduce heat loss.

### 2.3 Radial conduction through a cylindrical wall

For a cylindrical tube of length L, the area normal to radial heat transfer changes with radius:

$$
A(r)=2\pi rL.
$$

For constant conductivity and steady radial conduction,

$$
Q=-2\pi k_{\mathrm{th}}Lr\frac{dT}{dr}.
$$

Integrate from the inner radius r_i to the outer radius r_o:

$$
T_o-T_i=-\frac{Q}{2\pi k_{\mathrm{th}}L}
\ln\left(\frac{r_o}{r_i}\right).
$$

$$
\boxed{
Q=\frac{2\pi k_{\mathrm{th}}L(T_i-T_o)}
{\ln(r_o/r_i)}
},
\qquad
\boxed{
R_{\mathrm{cond,cyl}}=
\frac{\ln(r_o/r_i)}{2\pi k_{\mathrm{th}}L}
}.
$$

This geometry is useful for glass tubes, reactor pipes, and cylindrical heat-exchanger walls.

### 2.4 Transient conduction and thermal diffusivity

When the wall has appreciable heat storage, a steady resistance alone is insufficient. For constant properties, the transient conduction equation is

$$
\rho C_p\frac{\partial T}{\partial t}
=k_{\mathrm{th}}\nabla^2T+\dot q'''_{\mathrm{gen}}.
$$

The volumetric heat generation rate is measured in W/m³. Thermal diffusivity determines how rapidly temperature disturbances penetrate a material:

$$
\alpha_{\mathrm{th}}=\frac{k_{\mathrm{th}}}{\rho C_p}
\qquad [\mathrm{m^2/s}].
$$

A lumped model can be used when internal temperature gradients are negligible. Otherwise, resolve the spatial temperature field or introduce additional thermal states.

## 3. Convection — Newton's law of cooling

<img width="1019" height="590" alt="image" src="https://github.com/user-attachments/assets/e23ee8e8-452f-46c6-b636-04d0bc5940bf" />


Convection describes heat transfer between a surface and a moving fluid. Conduction through the near-wall fluid and motion in the bulk fluid both contribute to the heat transfer rate.

### 3.1 Surface convection and boundary layer

For heat flowing from a fluid at bulk temperature T_infinity into a colder surface at T_s,

$$
\boxed{Q=hA(T_\infty-T_s)}.
$$

For heat flowing outward from a hot surface, use the opposite temperature difference:

$$
Q_{\mathrm{surface\to fluid}}=hA(T_s-T_\infty).
$$

| Symbol | Meaning | SI unit |
| --- | --- | --- |
| h | Convective heat transfer coefficient | W/(m² K) |
| A | Wetted heat transfer area | m² |
| T_infinity | Bulk fluid temperature | K |
| T_s | Surface temperature | K |

The heat transfer coefficient relates the surface heat flux to the bulk-to-surface temperature difference. It depends on fluid properties, flow velocity, geometry, boundary-layer conditions, and the flow regime. In contrast, conductivity k_th is a material property.

At an impermeable wall, conduction through the fluid immediately adjacent to the wall carries energy across the wall-fluid interface. The effective convection coefficient accounts for the transport through the fluid thermal boundary layer.

### 3.2 Forced and natural convection

- **Forced convection:** a pump, fan, or impeller drives fluid motion. Examples include coolant circulating through a jacket and a mechanically agitated reactor.
- **Natural convection:** buoyancy drives fluid motion because temperature differences change fluid density.
- Increasing forced-flow velocity or agitation often increases the heat transfer coefficient by reducing thermal boundary-layer resistance.

### 3.3 Convection resistance

Rearrange Newton's cooling law:

$$
Q=\frac{T_\infty-T_s}{1/(hA)}.
$$

Thus,

$$
\boxed{R_{\mathrm{conv}}=\frac{1}{hA}}.
$$

Larger area and larger heat transfer coefficient reduce the convection resistance.

### 3.4 Dimensionless groups and heat-transfer correlations

Convection coefficients are often obtained using experimental or theoretical correlations based on dimensionless numbers.

$$
\mathrm{Nu}=\frac{hL_c}{k_f},
\qquad
\mathrm{Re}=\frac{\rho vL_c}{\mu},
\qquad
\mathrm{Pr}=\frac{\mu C_p}{k_f}.
$$

- Nusselt number (Nu): dimensionless heat transfer coefficient.
- Reynolds number (Re): ratio of inertial to viscous effects.
- Prandtl number (Pr): ratio of momentum diffusivity to thermal diffusivity.

A typical forced-convection correlation has the form

$$
\mathrm{Nu}=a\,\mathrm{Re}^{\,b}\mathrm{Pr}^{\,c},
\qquad
h=\frac{k_f\mathrm{Nu}}{L_c}.
$$

The coefficients depend on the geometry and regime. A representative turbulent internal-flow correlation can have a Reynolds-number exponent near 0.8. This motivates a flow-dependent coefficient, but the exponent is not universal.

In the CHMENG 162 battery model, the specified empirical overall coefficient is

$$
U(F)=\beta F^{0.8}.
$$

Consequently,

$$
Q=\beta F^{0.8}A(T_b-T_c).
$$

Heat transfer becomes nonlinear because both flow and temperature difference can vary.

## 4. Thermal resistance and overall heat transfer coefficient

### 4.1 General thermal circuit

$$
\boxed{Q=\frac{T_1-T_2}{R_{\mathrm{th}}}}.
$$

Temperature difference is the driving force, thermal resistance opposes heat transfer, and Q is positive from location 1 toward location 2 when the first temperature is higher.

$$
[R_{\mathrm{th}}]=\frac{\mathrm K}{\mathrm W},
\qquad
\left[\frac{1}{R_{\mathrm{th}}}\right]
=\frac{\mathrm W}{\mathrm K}.
$$

<img width="639" height="418" alt="Screenshot 2026-12-16 at 12 19 39 AM" src="https://github.com/user-attachments/assets/6a9e7e6e-f5fa-47cb-846d-a836270f4058" />


The reciprocal of resistance is thermal conductance. The equation is analogous to Ohm's law for electrical circuits.

| Electrical | Thermal |
| --- | --- |
| Voltage difference | Temperature difference |
| Current | Heat transfer rate |
| Electrical resistance | Thermal resistance |
| Electrical capacitance | Thermal capacitance |

### 4.2 Reactor wall and cooling jacket — series resistance

~~~text
Reactor bulk T   | inner film | reactor wall | outer film | Coolant bulk Tj
                 |   R_i      |     R_w      |    R_o    |
                               Q --->
~~~

The heat path includes convection from reactor liquid to the inner wall, conduction across the wall, and convection from the outer wall to the coolant. Assuming negligible wall energy storage, the same heat rate passes through each resistance.

For a thin plane wall with equal heat transfer areas,

$$
R_i=\frac{1}{h_iA},
\qquad
R_w=\frac{L}{k_wA},
\qquad
R_o=\frac{1}{h_oA}.
$$

$$
\begin{aligned}
T-T_j
&=(T-T_{w,i})+(T_{w,i}-T_{w,o})+(T_{w,o}-T_j)\\
&=Q(R_i+R_w+R_o).
\end{aligned}
$$

Thus,

$$
\boxed{R_{\mathrm{total}}=R_i+R_w+R_o}
$$

and

$$
Q=\frac{T-T_j}{R_{\mathrm{total}}}.
$$

Define the overall heat transfer coefficient U by

$$
\boxed{UA=\frac{1}{R_{\mathrm{total}}}}.
$$

Then

$$
\boxed{Q=UA(T-T_j)}.
$$

For equal areas,

$$
\boxed{\frac{1}{U}=\frac{1}{h_i}+\frac{L}{k_w}+\frac{1}{h_o}}.
$$

Fouling adds resistance and therefore lowers the overall heat transfer coefficient. For cylindrical surfaces, use the actual inner and outer areas and cylindrical wall resistance:

$$
R_{\mathrm{total}}=
\frac{1}{h_iA_i}
+\frac{\ln(r_o/r_i)}{2\pi k_wL}
+\frac{1}{h_oA_o}.
$$

The overall coefficient must be specified on an area basis, with

$$
U_iA_i=U_oA_o=\frac{1}{R_{\mathrm{total}}}.
$$

### 4.3 Parallel paths

If heat can leave a body through multiple independent paths to the same surrounding temperature, their conductances add:

$$
Q_{\mathrm{total}}=\sum_i \frac{T_1-T_2}{R_i},
\qquad
\frac{1}{R_{\mathrm{eq}}}=\sum_i\frac{1}{R_i}.
$$

### 4.4 Worked thermal resistance example

Assume a plane wall of area 2 m² and thickness 0.005 m, conductivity 15 W/(m K), reactor-side heat transfer coefficient 500 W/(m² K), and jacket-side coefficient 1000 W/(m² K). The temperatures are 60°C and 20°C.

$$
R_i=0.001,\qquad
R_w=\frac{0.005}{15(2)}=0.0001667,\qquad
R_o=0.0005
$$

with each resistance in K/W.

$$
R_{\mathrm{total}}=0.0016667\ \mathrm{K/W},
\qquad
UA=600\ \mathrm{W/K},
\qquad
U=300\ \mathrm{W/(m^2K)}.
$$

$$
\boxed{Q=600(60-20)=24{,}000\ \mathrm W}.
$$

The reactor-side film provides the largest individual resistance in this illustrative example, so changes to that film have a substantial effect on total heat transfer.

## 5. Other heat transfer and generation terms

### 5.1 Thermal radiation
<img width="650" height="656" alt="image" src="https://github.com/user-attachments/assets/680a79ed-94b3-407e-ad9e-08ef8a36a4f0" />


For a small gray surface exchanging radiation with large isothermal surroundings,

$$
Q_{\mathrm{rad,in}}=\epsilon\sigma A(T_{\mathrm{sur}}^4-T_s^4).
$$

Emissivity is dimensionless and the Stefan–Boltzmann constant is approximately

$$
\sigma=5.6704\times10^{-8}\ \mathrm{W/(m^2K^4)}.
$$

Use absolute temperatures in kelvin. Radiation is inherently nonlinear. A local linearized radiative coefficient near a common temperature can be written as

$$
h_{\mathrm{rad}}\approx 4\epsilon\sigma\bar T^3.
$$

Incident solar heating can be modeled as

$$
Q_{\mathrm{solar}}=\alpha_s A q''_{\mathrm{solar}},
$$

where alpha_s is the absorptivity and A is the effective illuminated area.

### 5.2 Chemical reaction heat

For a reaction rate r measured in mol/(m³ s) and molar reaction enthalpy in J/mol,

$$
\boxed{Q_{\mathrm{rxn}}=(-\Delta H_R)rV}.
$$

Exothermic reactions have negative reaction enthalpy and contribute positive heat. Endothermic reactions consume sensible heat. For first-order Arrhenius kinetics,

$$
r=k_0\exp\left(-\frac{E_a}{R_gT}\right)C_A.
$$

$$
Q_{\mathrm{rxn}}=(-\Delta H_R)Vk_0
\exp\left(-\frac{E_a}{R_gT}\right)C_A.
$$

The temperature sensitivity at fixed concentration and volume is

$$
\frac{\partial Q_{\mathrm{rxn}}}{\partial T}
=Q_{\mathrm{rxn}}\frac{E_a}{R_gT^2}.
$$

For an exothermic reaction, this sensitivity is positive, giving a potentially destabilizing thermal feedback mechanism. The full system dynamics govern stability.

### 5.3 Electrical heating

For a resistive electrical element,

$$
Q_{\mathrm{elec}}=I_{\mathrm{el}}^2R_e=V_{\mathrm{el}}I_{\mathrm{el}}
=\frac{V_{\mathrm{el}}^2}{R_e}.
$$

For a battery pack, electrical resistive heating and chemical heat generation may both contribute to the energy balance.

### 5.4 Mechanical power and biological heat

Mechanical input from agitation can be represented by

$$
P=\mathcal T\omega=N_P\rho N^3D^5.
$$

The empirical power-number expression applies to the appropriate impeller and flow conditions. If dissipated in the liquid, that input contributes to its sensible-energy balance.

For a bioreactor, a simplified metabolic heat generation term is

$$
Q_{\mathrm{bio}}=q_HXV.
$$

Here q_H is the specific heat generation rate per unit biomass, and X is the biomass mass concentration. Use a consistent reaction or metabolic heat accounting framework.

### 5.5 Phase change

A phase-change heat duty has magnitude

$$
|Q_{\mathrm{phase}}|=\dot m|\Delta H_{\mathrm{phase}}|.
$$

Evaporation and melting absorb energy, while condensation and freezing release it. For a sensible-temperature balance, latent heat may be represented explicitly if it has not already been included in stream enthalpies.

## 6. Heat transfer in a jacketed CSTR

<img width="2008" height="1513" alt="image" src="https://github.com/user-attachments/assets/7c1240f5-9e8e-45b4-8402-a0146e53f1de" />


### 6.1 Process variables and modeling assumptions

A well-mixed exothermic CSTR receives feed, produces an outlet stream, generates reaction heat, and transfers heat to a circulating coolant.

~~~mermaid
flowchart LR
    Feed["Feed: F, Tin, CA,in"] --> R["Reactor: V, T, CA"]
    R --> Prod["Product: Fout, T, CA"]
    Cool["Coolant inlet: Fj, Tj,in"] --> J["Cooling jacket: Vj, Tj"]
    J --> Out["Coolant outlet: Fj, Tj"]
    R -->|"UA(T − Tj)"| J
~~~

Assume perfect mixing in both volumes, constant liquid densities and heat capacities, constant reactor and jacket volumes, first-order reaction in the reactor only, and negligible thermal accumulation in the wall. Neglect heat losses to the environment and shaft power unless specified.

| Variable | Role in process control |
| --- | --- |
| Reactor temperature T | State and typical controlled output |
| Jacket temperature Tj | Thermal state |
| Reactant concentration CA | Species state |
| Coolant flow Fj | Typical manipulated variable |
| Feed temperature Tin | Disturbance |
| Coolant inlet temperature Tj,in | Disturbance |
| Feed concentration CA,in | Disturbance |
| Heat input or jacket inlet temperature | Alternative manipulated variable if adjustable |

### 6.2 Overall and species balances

For constant density and reactor volume,

$$
\frac{dV}{dt}=F_{\mathrm{in}}-F_{\mathrm{out}}=0,
\qquad
F_{\mathrm{in}}=F_{\mathrm{out}}=F.
$$

The first-order reactant balance is

$$
\frac{d(VC_A)}{dt}
=FC_{A,\mathrm{in}}-FC_A-Vr.
$$

With constant V,

$$
\boxed{
\frac{dC_A}{dt}
=\frac{F}{V}(C_{A,\mathrm{in}}-C_A)
-k_0e^{-E_a/(R_gT)}C_A
}.
$$

### 6.3 Reactor energy balance

Choose positive heat transfer from reactor to jacket when the reactor is hotter:

$$
Q_{R\to j}=UA(T-T_j).
$$

The reactor's sensible thermal accumulation equals inlet/outlet enthalpy transport plus reaction heat minus heat transferred to the jacket.

$$
\boxed{
\begin{aligned}
\rho VC_p\frac{dT}{dt}
={}&\rho FC_p(T_{\mathrm{in}}-T)\\
&+(-\Delta H_R)Vr\\
&-UA(T-T_j).
\end{aligned}
}
$$

### 6.4 Cooling-jacket energy balance

The jacket receives the heat removed from the reactor. Fresh coolant carries energy into the jacket and the outlet carries energy away.

$$
\boxed{
\rho_jV_jC_{p,j}\frac{dT_j}{dt}
=\rho_jF_jC_{p,j}(T_{j,\mathrm{in}}-T_j)
+UA(T-T_j)
}.
$$

The interfacial heat term enters the two equations with opposite signs. Adding the reactor and jacket balances cancels it, as expected from conservation of total energy in the combined control volume.

### 6.5 Steady-state operation

At equilibrium,

$$
\frac{dT}{dt}=\frac{dT_j}{dt}=\frac{dC_A}{dt}=0.
$$

The heat removed from the reactor equals the sensible heat carried away by the coolant:

$$
\overline{UA}(\bar T-\bar T_j)
=\rho_j\bar F_j C_{p,j}(\bar T_j-\bar T_{j,\mathrm{in}}).
$$

For fixed flow, define H = UA and W = rho_j Fj Cp,j. Eliminating the jacket temperature gives

$$
Q_{\mathrm{removed,ss}}
=\frac{HW}{H+W}(T-T_{j,\mathrm{in}}).
$$

The effective steady-state conductance reflects both wall heat transfer and the coolant's capacity to transport energy away. At true steady state the heat flow can be nonzero even though accumulation is zero.

### 6.6 Example of flow-dependent heat transfer and linearization

If the overall heat transfer coefficient depends on the jacket flow,

$$
U(F_j)=\beta F_j^{0.8},
\qquad
Q(F_j,T,T_j)=U(F_j)A(T-T_j),
$$

then the nonlinear heat-transfer term depends on three variables. Define deviation variables:

$$
\Delta T=T-\bar T,\qquad
\Delta T_j=T_j-\bar T_j,\qquad
\Delta F_j=F_j-\bar F_j.
$$

First-order Taylor expansion about the operating point gives

$$
\begin{aligned}
\Delta Q \approx{}&
\left.\frac{\partial Q}{\partial T}\right|_{\mathrm{ss}}\Delta T+
\left.\frac{\partial Q}{\partial T_j}\right|_{\mathrm{ss}}\Delta T_j+
\left.\frac{\partial Q}{\partial F_j}\right|_{\mathrm{ss}}\Delta F_j\\
={}&
\bar UA(\Delta T-\Delta T_j)
+0.8\beta\bar F_j^{-0.2}A(\bar T-\bar T_j)\Delta F_j.
\end{aligned}
$$

The reaction heat also depends on concentration and temperature, so the full CSTR state-space Jacobian must include both derivatives. Using deviation states and a deviation input, the general linearized model is

$$
\dot{\mathbf x}=\mathbf A\mathbf x+\mathbf B\mathbf u+\mathbf E\mathbf d,
\qquad
\mathbf y=\mathbf C\mathbf x+\mathbf D\mathbf u.
$$

All Jacobian coefficients are evaluated at the nominal steady state. Products of deviation variables are discarded in a first-order approximation.

### 6.7 When wall thermal capacitance matters

If the reactor wall stores appreciable energy, introduce a wall-temperature state. A simplified lumped wall model with conductances H_i and H_o (including any assigned wall conduction resistance) is

$$
M_wC_{p,w}\frac{dT_w}{dt}
=H_i(T-T_w)-H_o(T_w-T_j).
$$

Use the corresponding reactor-to-wall and wall-to-jacket terms in the adjacent balances. This yields an additional dynamic state and may introduce a further time constant. The simpler overall UA model assumes that wall-temperature dynamics are fast compared with the reactor and coolant dynamics.

## 7. Transfer functions and thermal time constant

### 7.1 A closed, lumped thermal system

The smart sunglasses temperature-sensing element in CHMENG 162 can be modeled as a perfectly mixed liquid with effective convection resistance:

$$
R_{\mathrm{th}}=\frac{1}{h_fA}.
$$

An energy balance gives

$$
\rho VC_p\frac{dT_L}{dt}=\frac{T_a-T_L}{R_{\mathrm{th}}}.
$$

Rearranging,

$$
\underbrace{R_{\mathrm{th}}\rho VC_p}_{\tau_d}
\frac{dT_L}{dt}+T_L=T_a.
$$

The nominal steady-state temperatures are equal. Define temperature deviations from these nominal values and take the Laplace transform under zero initial deviation:

$$
(\tau_ds+1)\widetilde T_L(s)=\widetilde T_a(s).
$$

$$
\boxed{
G_d(s)=\frac{\widetilde T_L(s)}{\widetilde T_a(s)}
=\frac{1}{\tau_ds+1},
\qquad
\tau_d=R_{\mathrm{th}}C_{\mathrm{th}}
=\frac{\rho VC_p}{h_fA}
}.
$$

The thermal time constant has dimensions of time:

$$
[\tau_d]=
\frac{\mathrm K}{\mathrm W}\frac{\mathrm J}{\mathrm K}
=\frac{\mathrm J}{\mathrm W}=\mathrm s.
$$

The gain is one: the liquid eventually reaches the changed surrounding temperature. For a step of magnitude Delta T_a,

$$
\Delta T_L(t)=\Delta T_a\left(1-e^{-t/\tau_d}\right).
$$

One time constant corresponds to 63.2% of the final change. About three time constants correspond to 95%.

### 7.2 Flow-through heated tank

For a constant-volume tank with a fixed flow and a controlled heater duty,

$$
\rho VC_p\frac{dT}{dt}
=\rho FC_p(T_{\mathrm{in}}-T)+Q_H.
$$

The temperature deviation model is

$$
\tau\frac{d\Delta T}{dt}+\Delta T
=\Delta T_{\mathrm{in}}+K_Q\Delta Q_H,
\quad
\tau=\frac{V}{F},
\quad
K_Q=\frac{1}{\rho FC_p}.
$$

At zero initial deviation,

$$
\frac{\Delta T(s)}{\Delta Q_H(s)}
=\frac{K_Q}{\tau s+1},
\qquad
\frac{\Delta T(s)}{\Delta T_{\mathrm{in}}(s)}
=\frac{1}{\tau s+1}.
$$

These ratios hold the other input deviation at zero. The residence time V/F is the first-order time constant of this simple mixing model.

### 7.3 Battery and cooling jacket

Another CHMENG 162 example has both resistive and reaction heat generation:

$$
M_bC_{p,b}\frac{dT_b}{dt}
=I_{\mathrm{el}}^2R_e+Q_{\mathrm{rxn}}
-\beta F^{0.8}A(T_b-T_c).
$$

$$
\rho VC_{p,c}\frac{dT_c}{dt}
=\rho FC_{p,c}(T_{c,\mathrm{in}}-T_c)
+\beta F^{0.8}A(T_b-T_c).
$$

The sign pattern is the same as the jacketed reactor. Both temperature states have their own thermal capacitance. Flow affects the coolant enthalpy transport and overall heat transfer coefficient.

## 8. Formula summary for process dynamics and control

| Term | Use |
| --- | --- |
| Thermal capacitance times temperature derivative | Energy accumulation |
| Mass flow times specific heat times temperature difference | Open-system sensible-energy transport |
| Convection coefficient times area times temperature difference | Surface convection |
| Conductivity times area times temperature gradient | Conduction |
| Overall heat transfer coefficient times area times temperature difference | Reactor–jacket heat exchange |
| Temperature difference divided by thermal resistance | Thermal circuit |
| Negative reaction enthalpy times reaction rate and volume | Reaction heat |
| Current squared times electrical resistance | Joule heating |
| Thermal resistance times thermal capacitance | First-order thermal time constant |

The essential modeling procedure is to identify the control volumes, determine their thermal storage, write overall mass balances where volume or mass can vary, identify every energy transfer or generation term, and assemble the temperature ODEs with consistent signs and units. Convert to deviation variables and linearize only when a linear model or transfer function is required.


## Part B: Heat Transfer — Equations and Engineering Examples (Sections 1–9)

> **Technical note:** Dimensional consistency is enforced in the combined heat transfer balance by using heat transfer rates ($\mathrm{W}$) rather than directly adding heat fluxes ($\mathrm{W/m^2}$) to energy accumulation rates ($\mathrm{W}$). Thermal resistance equations and semiconductor / 3D IC packaging examples are included to bridge lecture fundamentals with thermal simulation workflows.

### 1. Modes of Heat Transfer

| Mode | Physical mechanism | Governing equation | Engineering examples |
| --- | --- | --- | --- |
| Conduction | Energy transfer through molecular interactions, lattice vibrations and electrons | $q''=-k\dfrac{dT}{dx}$ | Heat transfer through a silicon wafer, semiconductor package, reactor wall |
| Convection | Molecular conduction combined with bulk fluid motion | $q''=h(T_s-T_\infty)$ | Heat exchanger, CPU cooling, bioreactor cooling jacket |
| Radiation | Energy transfer through electromagnetic waves | $q''=\varepsilon\sigma(T_s^4-T_{\mathrm{sur}}^4)$ | Rapid thermal annealing (RTA), furnace heating, solar radiation |
| Evaporation | Energy absorption during liquid-to-vapor phase transition | $\dot Q=\dot m_{\mathrm{evap}}h_{fg}$ | Cooling tower, evaporative cooling, solvent drying |

### 2. Important Parameters

| Symbol | Physical meaning | SI unit |
| --- | --- | --- |
| $q''$ | Heat flux | $\mathrm{W/m^2}$ |
| $\dot Q$ | Heat transfer rate | $\mathrm{W}$ |
| $k$ | Thermal conductivity | $\mathrm{W/(m\cdot K)}$ |
| $h$ | Convective heat transfer coefficient | $\mathrm{W/(m^2\cdot K)}$ |
| $T_s$ | Surface temperature | $\mathrm{K}$ |
| $T_\infty$ | Bulk fluid temperature | $\mathrm{K}$ |
| $T_{\mathrm{sur}}$ | Surroundings temperature | $\mathrm{K}$ |
| $\varepsilon$ | Surface emissivity | Dimensionless |
| $\sigma$ | Stefan–Boltzmann constant | $5.67\times10^{-8}\ \mathrm{W/(m^2\cdot K^4)}$ |
| $\rho$ | Density | $\mathrm{kg/m^3}$ |
| $c_p$ | Specific heat capacity | $\mathrm{J/(kg\cdot K)}$ |
| $\alpha=k/(\rho c_p)$ | Thermal diffusivity | $\mathrm{m^2/s}$ |
| $\dot q_{\mathrm{gen}}$ | Volumetric heat generation | $\mathrm{W/m^3}$ |
| $h_{fg}$ | Latent heat of vaporization | $\mathrm{J/kg}$ |

The relationship between heat flux and heat transfer rate, assuming uniform flux, is:

$$
\boxed{\dot Q=q''A}
$$

### 3. Combined Heat Transfer — Energy Balance

$$
\boxed{
\frac{dE_{\mathrm{CV}}}{dt}
=
\dot Q_{\mathrm{in}}-\dot Q_{\mathrm{out}}+\dot E_{\mathrm{gen}}
}
$$

For a stationary system without mass flow or work:

| Energy balance term | Equation | Example |
| --- | --- | --- |
| Energy accumulation | $\rho Vc_p\dfrac{dT}{dt}$ | Temperature increase during wafer heating |
| Conduction | $\dot Q=-kA\dfrac{dT}{dx}$ | Heat transfer through a silicon substrate |
| Convection | $\dot Q=hA(T_s-T_\infty)$ | Cooling water removing heat |
| Radiation | $\dot Q=\varepsilon\sigma A(T_s^4-T_{\mathrm{sur}}^4)$ | Radiation from a heated wafer |
| Heat generation | $\dot E_{\mathrm{gen}}=\dot q_{\mathrm{gen}}V$ | Joule heating inside an IC |
| Steady state | $\dfrac{dE_{\mathrm{CV}}}{dt}=0$ | Electronic device at thermal equilibrium |

Sign convention:
- Positive ($+$): heat entering the control volume.
- Negative ($-$): heat leaving the control volume.

For steady-state conduction through a wall followed by convection and radiation from its surface:

$$
\boxed{
\frac{k(T_1-T_s)}{L}
=
h(T_s-T_\infty)
+
\varepsilon\sigma(T_s^4-T_{\mathrm{sur}}^4)
}
$$

### 4. General Heat Conduction Equation

Derived from conservation of energy + Fourier's law:

$$
\boxed{
\rho c_p\frac{\partial T}{\partial t}
=
\nabla\cdot(k\nabla T)+\dot q_{\mathrm{gen}}
}
$$

For an isotropic material with constant thermal conductivity:

$$
\boxed{
\frac{\partial T}{\partial t}
=
\alpha\nabla^2T+
\frac{\dot q_{\mathrm{gen}}}{\rho c_p}
}
$$

#### Coordinate systems

| Coordinate system | Variables | Engineering applications |
| --- | --- | --- |
| Cartesian | $x,y,z$ | Silicon wafers, RDL layers, IC packages, flat plates |
| Cylindrical | $r,\theta,z$ | Pipes, TSVs, cylindrical reactors, heat exchangers |
| Spherical | $r,\theta,\phi$ | Catalyst particles, droplets, spherical pellets |

**Cartesian coordinates**

$$
\rho c_p\frac{\partial T}{\partial t}
=
\frac{\partial}{\partial x}
\left(k_x\frac{\partial T}{\partial x}\right)
+
\frac{\partial}{\partial y}
\left(k_y\frac{\partial T}{\partial y}\right)
+
\frac{\partial}{\partial z}
\left(k_z\frac{\partial T}{\partial z}\right)
+\dot q_{\mathrm{gen}}
$$

**Cylindrical coordinates**

$$
\begin{aligned}
\rho c_p\frac{\partial T}{\partial t}
={}&
\frac{1}{r}\frac{\partial}{\partial r}
\left(k_r r\frac{\partial T}{\partial r}\right)\\
&+\frac{1}{r^2}\frac{\partial}{\partial\theta}
\left(k_\theta\frac{\partial T}{\partial\theta}\right)\\
&+\frac{\partial}{\partial z}
\left(k_z\frac{\partial T}{\partial z}\right)
+\dot q_{\mathrm{gen}}
\end{aligned}
$$

**Spherical coordinates**

$$
\begin{aligned}
\rho c_p\frac{\partial T}{\partial t}
={}&
\frac{1}{r^2}\frac{\partial}{\partial r}
\left(k_r r^2\frac{\partial T}{\partial r}\right)\\
&+\frac{1}{r^2\sin\theta}\frac{\partial}{\partial\theta}
\left(k_\theta\sin\theta\frac{\partial T}{\partial\theta}\right)\\
&+\frac{1}{r^2\sin^2\theta}\frac{\partial}{\partial\phi}
\left(k_\phi\frac{\partial T}{\partial\phi}\right)
+\dot q_{\mathrm{gen}}
\end{aligned}
$$

### 5. Common Assumptions and Simplifications

| Assumption | Mathematical implication | Example |
| --- | --- | --- |
| Steady state | $\dfrac{\partial T}{\partial t}=0$ | IC operating at thermal equilibrium |
| Transient state | $\dfrac{\partial T}{\partial t}\neq0$ | Wafer heating during annealing |
| 1D conduction | $T=T(x,t)$ | Through-thickness wafer heat transfer |
| 2D conduction | $T=T(x,y,t)$ | Chip cross-sectional thermal simulation |
| No heat generation | $\dot q_{\mathrm{gen}}=0$ | Passive insulation layer |
| Internal heat generation | $\dot q_{\mathrm{gen}}\neq0$ | Powered semiconductor chip |
| Isotropic material | $k_x=k_y=k_z=k$ | Homogeneous isotropic material model |
| Anisotropic material | Conductivity depends on direction | Multilayer IC package, graphite heat spreader |
| Constant properties | $k,\rho,c_p=\text{constant}$ | Small temperature-range approximation |

For constant thermal conductivity:

| Physical condition | Simplified governing equation |
| --- | --- |
| 1D steady state, no generation | $\dfrac{d^2T}{dx^2}=0$ |
| 1D steady state, heat generation | $\dfrac{d^2T}{dx^2}+\dfrac{\dot q_{\mathrm{gen}}}{k}=0$ |
| 1D transient, no generation | $\dfrac{\partial T}{\partial t}=\alpha\dfrac{\partial^2T}{\partial x^2}$ |
| 2D steady state, no generation | $\dfrac{\partial^2T}{\partial x^2}+\dfrac{\partial^2T}{\partial y^2}=0$ |
| 1D steady cylindrical radial conduction | $\dfrac{1}{r}\dfrac{d}{dr}\left(r\dfrac{dT}{dr}\right)=0$ |
| 1D steady spherical radial conduction | $\dfrac{1}{r^2}\dfrac{d}{dr}\left(r^2\dfrac{dT}{dr}\right)=0$ |

The last two cases assume no internal heat generation.

### 6. Boundary Conditions

Using $n$ as the outward surface-normal direction:

| Boundary condition | Mathematical expression | Engineering example |
| --- | --- | --- |
| Constant temperature — Dirichlet | $T=T_s$ | Wafer contacting a temperature-controlled hot plate |
| Specified outward heat flux — Neumann | $-k\dfrac{\partial T}{\partial n}=q_s''$ | Applied thermal load at a chip surface |
| Adiabatic | $\dfrac{\partial T}{\partial n}=0$ | Ideally insulated reactor wall |
| Symmetry | $\dfrac{\partial T}{\partial n}=0$ | Centerline of a symmetric chip |
| Convection — Robin | $-k\dfrac{\partial T}{\partial n}=h(T_s-T_\infty)$ | Air or liquid cooling |
| Radiation | $-k\dfrac{\partial T}{\partial n}=\varepsilon\sigma(T_s^4-T_{\mathrm{sur}}^4)$ | Wafer inside a furnace |
| Combined convection and radiation | $-k\dfrac{\partial T}{\partial n}=h(T_s-T_\infty)+\varepsilon\sigma(T_s^4-T_{\mathrm{sur}}^4)$ | Electronic package exposed to air |
| Initial condition | $T(x,y,z,0)=T_0(x,y,z)$ | Starting temperature before transient heating |

### 7. Thermal Resistance Analogy

$$
\boxed{\dot Q=\frac{\Delta T}{R_{\mathrm{th}}}}
$$

Analogous to Ohm's law:

$$
I=\frac{\Delta V}{R}
$$

| Thermal resistance | Equation | Example |
| --- | --- | --- |
| Plane wall conduction | $R_{\mathrm{cond}}=\dfrac{L}{kA}$ | Silicon wafer, thermal interface material |
| Cylindrical conduction | $R_{\mathrm{cond}}=\dfrac{\ln(r_o/r_i)}{2\pi kL}$ | Pipe wall, TSV |
| Spherical conduction | $R_{\mathrm{cond}}=\dfrac{1}{4\pi k}\left(\dfrac{1}{r_i}-\dfrac{1}{r_o}\right)$ | Spherical catalyst pellet |
| Convection | $R_{\mathrm{conv}}=\dfrac{1}{hA}$ | Chip-to-coolant interface |
| Thermal contact | $R_{\mathrm{contact}}=\dfrac{1}{h_cA}$ | Chip-to-heat-spreader interface |
| Series resistance | $R_{\mathrm{total}}=\sum_i R_i$ | Multilayer semiconductor package |
| Parallel resistance | $\dfrac{1}{R_{\mathrm{total}}}=\sum_i \dfrac{1}{R_i}$ | Multiple heat dissipation paths |

### 8. Worked Numerical Examples

| Mode | Given conditions | Calculation | Result |
| --- | --- | --- | --- |
| Conduction | Silicon, $k=150$, $L=0.5\ \mathrm{mm}$, $\Delta T=10\ \mathrm{K}$ | $150(10)/0.0005$ | $3\times10^6\ \mathrm{W/m^2}$ |
| Convection | $h=50$, $T_s=80^\circ\mathrm{C}$, $T_\infty=25^\circ\mathrm{C}$ | $50(80-25)$ | $2{,}750\ \mathrm{W/m^2}$ |
| Radiation | $\varepsilon=0.8$, $T_s=353.15\ \mathrm{K}$, $T_{\mathrm{sur}}=298.15\ \mathrm{K}$ | $0.8\sigma(353.15^4-298.15^4)$ | $\approx 347\ \mathrm{W/m^2}$ |
| Evaporation | $\dot m=0.001\ \mathrm{kg/s}$, $h_{fg}=2.26\times10^6\ \mathrm{J/kg}$ | $0.001(2.26\times10^6)$ | $2{,}260\ \mathrm{W}$ |
| Heat generation | Chip power $= 10\ \mathrm{W}$, volume $= 50\ \mathrm{mm^3}$ | $10/(50\times10^{-9})$ | $2\times10^8\ \mathrm{W/m^3}$ |

### 9. Applications in 3D IC and Advanced Packaging

- **3D IC / HBM** (*Eliyan: The Ultimate Chiplet Interconnect* — Austin Lyons): Multilayer conduction, internal heat generation, and thermal hotspots.
- **FEM Thermal Simulation** (*Assessing Power, Integrity and Efficiency for Wafer-on-Wafer Technology* — Engineering.com): Solving the heat conduction PDE with realistic geometry, material properties, and boundary conditions.
- **Rapid Thermal Annealing** (주식회사 큐엠): Transient conduction and radiative heating.
- **Microchannel Cooling** (*Advanced Chip-Level Thermal Management Technologies for High-Power Integrated Processors: A Review*): Coupled fluid mechanics and convective heat transfer.

| Application | Dominant physics | Simulation method |
| --- | --- | --- |
| CoWoS / HBM thermal management | Multilayer conduction and internal heat generation | FEM |
| TSV thermal analysis | 3D conduction and thermal expansion | Coupled thermal–structural FEM |
| CMP temperature distribution | Frictional heat generation, conduction and convection | CFD / FEM |
| Microchannel liquid cooling | Fluid flow, convection and solid conduction | Conjugate heat transfer (CHT) |
| Wafer annealing | Transient conduction and radiation | Transient FEM |
| Bioreactor cooling jacket | Forced convection and wall conduction | CFD / energy balance |
| Heat exchanger design | Convection and conduction | LMTD / NTU / CFD |
