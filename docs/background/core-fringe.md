# Core-fringe Degradation

## Background

Reactive behavior of contaminants in the context of biodegradation is typically divided into two categories depending on the location at which it occurs: in the plume interior (core) or at the plume fringe. 

In biodegradation reactions of petroleum-hydrocarbons, the contaminants act as electron donor (ED) and their consumtion requires availability of electron acceptors (EA), such as oxygen, nitrate, or iron (III).

Processes such as aerobic respiration, denitrification, and sulphate reduction are reflected through reactions taking place at the plume fringes. Within the plume, electron acceptors such as oxygen and nitrate are quickly consumed. Supply of electron acceptors from background groundwater into the plume is limited by dispersion at the plume fringes.

Plume core degradation is the result of anaerobic processes involving manganese reduction, iron reduction, sulphate reduction and methanogenesis. Electron acceptors for these processes are available for overall plume degradation, but reactions are generally slow. 

Both degradation processes can be included to a reactive transport model using different mathematical approaches. Core degradation can be reflected through linear decay. Mathematically, the process is directly included in the ADE formulation and the magnitude of the decay is controlled by the decay rate $\mu$. Fringe-degradation can be included through superposition of the solution of the ADE (details specified below).

The idea of fringe-degradation in transport models goes back to *Borden and Bedient (1986)*, who used a numerical model of the 2D-ADE and focussed on oxygen as EA *(Borden et al, 1986)*. The concept was included in the BIOPLUME software and later in the BIOSCREEN screening tool as the *instantaneous reaction* model. Though, no analytical derivation of the approach was published until the paper of *Ham et al. (2004)* who presented a solution for steady state plumes. 

*Gutierrez-Neri et al., (2009)* first presented an analytical approach combining both reactive processes, core and fringe degradation, in contaminant plume modeling. *Hunkeler et al., (2010)* suggested a correction to parts of the solution. We make use of this corrected analytical model of the core-fringe degradation approach for implementation in `mibitrans`.

---

## Fringe Degradation

### Concept

We assume that the bimolecular reaction between the EA (e.g. oxygen or nitrate) and the ED (contaminants) is rapid compared to the groundwater flow velocity. Then, EA concentrations are the only limiting factor and EA and ED cannot co-exist.

The concentration of the contaminants (ED) after fringe degradation is obtained by superposition. Specifically, the available concentration of EA are subtracted from the ED concentration distribution taking into account the stoichiometric factors. 

$$
\begin{equation}\tag{1}
    C^\text{F}_\mathrm{ED} = \max\left\{ C_\mathrm{ED}^T - C_\mathrm{EA,f}^T~;~0 \right\}
\end{equation}
$$

Here, $C_\mathrm{EA}^T$ and $C_\mathrm{ED}^T $ are total concentrations of EA and ED prior to degradation. The formulation $C_\mathrm{EA,f}^T = \frac{C_\mathrm{EA}^T}{f}$ expresses the concentration of EA as the amount of electron donor it is capable of degrading. Specifically, $f$ captures how many $g$ of ED can be degraded with $1 g$ of EA depending on the reaction stoichiometry and molecular weight ratios. Find details in the subsection *Biodegradation stoichiometry* below.

Both concentrations can be determined from solving the non-reactive ADE, i.e. using one of the three transport model classed implemented in *mibitrans* (section *Reactive Transport Theory*). The formulation ensures non-negative concentrations as $C_\mathrm{ED} = 0$ in case of abundant EA concentrations.

### Assumptions

This conceptual model comes with several assumptions:

- Reaction between the EA and ED is rapid compared to the groundwater flow velocity.
- Velocity fields and transport coefficients, especially retardation are the same for ED and EA.
- In the presence of multiple EA species, there is no preference in the order of EA consumptions.
- In the presence of multiple ED (and EA), there is no preference for a specific pair of ED and EA.

*Koussis et al. (2003)* investigated the validity of the fringe-degradation concept (*instantaneous reaction*), through theoretical analysis and numerical modelling. They concluded that it is generally valid except near the source zone or during initial plume development. The analysis of *Ham et al. (2004)* highlighted further boundary values and limitations of the approach: for the derivation of the solution, continuous injection is assumed at the origin $C(x=0,y=0) = C_0$. The solution is constructed for steady state plumes. For transient cases, the approach is only formally valid where the retardation factor of the ED is equal to that of the EA. 

---

## Core-Fringe Degradation

The same concept of superposition is applied to construct the concentration of the contaminants (ED) after core-fringe degradation. The difference from Eq. (1) is that we do not use the total concentration of ED invariant to degradation, but the ED concentration subject to core degradation, i.e., with linear decay: 

$$
\begin{equation}\tag{2}
C^\text{CF}_{ED}(x,y,z,t)  = \max \left\{ C^\text{C}_{ED}(x,y,z,t) -  C_\mathrm{EA,f}^T~;~0 \right\} 
\end{equation}
$$

Similarly, we can construct the concentration distributions of EA after fringe degradation:

$$
\begin{equation}\tag{3}
 C_\mathrm{EA,f} = \max\left\{ C_\mathrm{EA,f}^T - C_\mathrm{ED}^C~;~0 \right\}
\end{equation}
$$

The concentration $C_\mathrm{EA,f}(x,y,z,t)$ is still expressed as amount of EA capable of degrading ED given stoichiometric relations. Actual concentrations of EA, $C_\mathrm{EA}(x,y,z,t)$ result from back-transformation. Details are outlined in the subsection *Biodegradation stoichiometry* below.

### Implementation in _mibitrans_

The principle is implemented for all three model classes in *mibitrans*. In each case, concentrations $C^\text{C}_{ED}$ and $C_\mathrm{EA,f}^T$ are determined using the solution of the respective model class. For the closed form equations of the `Bioscreen` and `Anatrans` model classes simplifications in the equations would be possible, following the lines of *Gutierrez-Neri et al., (2009)* and *Hunkeler et al., (2010)*, who based their derivation on the model of *Domenico, (1987)*. However, the integral form of the exact solution implemented in the `Mibitrans` model class prevents the application of these simplifications. Consequently, concentrations of ED's and EA's pre-degradation ($C^\text{C}_{ED}$ and $C_\mathrm{EA,f}^T$) are explicitly calculated and we use superposition to calculate concentrations post-degradation as specified in Eqs. (2) and (3).

### Example for `Bioscreen` - model

For illustration, we construct the concentration distributions for EDs and EAs after core-fringe degradation following the lines of *Hunkeler et al., (2010)*, who used the model of *Domenico, (1987)* as implemented in the `Bioscreen` - model. For details on the derivation, see *Hunkeler et al., (2010)* and *Gutierrez-Neri et al., (2009)*.

The total concentration of ED, invariant to degradation, can be written as 

$$
\begin{equation}\tag{4}
 C_\mathrm{ED}^T = \frac{C^0_\mathrm{ED}}{8}\cdot F_1(x,t) \cdot F_2(x,y) \cdot F_3(x,z)
\end{equation}
$$

Here $C^0_{ED}$ is the constant concentrations of ED in the source. We use short notations $F_i$ for the individual terms of the transport model (see section in  *Transport Model Implementations*):

$$
\begin{align}  
 F_1(x,t) & = \text{erfc}\left(\frac{x-vt}{2\sqrt{\alpha_x-vt}} \right)\tag{5} \\
 F_2(x,y) & = \text{erf}\left(\frac{y + Y/2}{2 \sqrt{\alpha_yx}}\right) - \text{erf}\left( \frac{y - Y/2}{2\sqrt{\alpha_yx}} \right) 
\tag{6} \\
 F_3(x,z) & = \text{erf}\left(\frac{z + Z/2}{2 \sqrt{\alpha_zx}}\right) - \text{erf}\left( \frac{z - Z/2}{2\sqrt{\alpha_zx}} \right) \tag{7}
\end{align}
$$

The concentration of ED subject to linear (core) degradation can be written as 

$$
\begin{equation}\tag{8}
 C_\mathrm{ED}^C = \frac{C^0_\mathrm{ED}}{8}\cdot F_0(x,\mu)\cdot \hat F_1(x,\mu,t) \cdot F_2(x,y) \cdot F_3(x,z)
\end{equation}
$$

where 

$$
\begin{align}
F_0(x,\mu) & = \exp{\left( \frac{x(1-P)}{2\alpha_x} \right)} \tag{9} \\
\hat F_1(x,\mu,t) &= \text{erfc}\left(\frac{x-vtP}{2\sqrt{\alpha_x vt}} \right) \tag{10}
\end{align}
$$

with $P=\sqrt{(1+4\mu\alpha_x/v)}$. The $P$ in the two terms (Eqs. 9 and 10), captures the effect of degradation. In case of no decay ($\mu = 0$) , $P$ reduced to $1$, and subsequently $F_0(\mu=0) = 1$ and $\hat F_1 = F_1$.

The total concentration of EA has the form 

$$
\begin{equation}\tag{11}
 C_\mathrm{EA,f}^T = C^0_\mathrm{EA,f} - \frac{C^0_\mathrm{EA,f}}{8}\cdot F_1(x,t) \cdot F_2(x,y) \cdot F_3(x,z)
\end{equation}
$$

Substituting the specific forms of the concentrations (Eqs. 8 and 11) into Eq. (2) results in the following (for simplification, we assume the non-negative case):

$$
\begin{align}
C^\text{CF}_{ED}(x,y,z,t)  
 & = \frac{C^0_\mathrm{ED}}{8}\cdot F_0\cdot \hat F_1 \cdot F_2 
\cdot F_3- \left(C^0_\mathrm{EA,f} - 
\frac{C^0_\mathrm{EA,f}}{8}\cdot F_1\cdot F_2 \cdot F_3\right)\nonumber\\
 & = C^\text{T}_{ED}(x,y,z,t) \left( 
\frac{F_0\cdot \hat F_1}{F_1} + \frac{C^0_\mathrm{EA,f}}{C^0_\mathrm{ED}}\right) - C^0_\mathrm{EA,f}\tag{12}
\end{align}
$$

where we made use of the total concentration of ED (Eq. 4). For $f=1$, Eq. (12) corresponds to the part of equation 7 of *Hunkeler et al., (2010)* considering the part where ED is in excess of EA.

---

## Biodegradation stoichiometry

In biodegradation reactions of hydrocarbons reaction stoichiometry is hardly ever 1:1. Fringe degradation reactions typically include multiple ED (such as BTEX) and the multiple EAs (such as oxygen, nitrate and sulfate). 

As an example we list here the (simplified) degradation reactions of benzene:

$$
\begin{equation}\tag{13}
C_6H_6 + 7.5O_2 \to 6CO_2 + 3H_2O
\end{equation}
$$

$$
\begin{equation}\tag{14}
6NO_3^- + 6H^+ + C_6H_6 \to 6CO_2 + 6H_2O + 3N_2
\end{equation}
$$

$$
\begin{equation}\tag{15}
7.5H^+ + 3.75SO_4^{2-} + C_6H_6 \to 6CO_2 + 3.75H_2S + 3H_2O
\end{equation}
$$

For simplifying calculations, we express the concentration of EA as the amount of electron donor it is capable of degrading 

$$
\begin{equation}\tag{16}
    C_\mathrm{EA,f}^T = \frac{C_\mathrm{EA}^T}{f}
\end{equation}
$$

with 

$$
\begin{equation}\tag{17}
f = \frac{\Phi_{EA:ED} M_{w,EA}}{M_{w,ED}} 
\end{equation}
$$

Here, $\Phi$ is the stoichiometric ratio of the reaction and $M_{w}$ are molecular weights.

For the example of Benzene degradation, we have $f_{B:O_2} = 3.1$, $f_{B:NO_3^-} = 4.8$, $f_{B:NO_3^-} = 4.6$. Here we use the stoichiometric ratios $\Phi_{EA:ED}$ of the reactions (Eqs. 13 - 15) and the molecular masses of the compounds: $M_{w,B}= 78.11$ g/mol, $M_{w,O_2} = 32$ g/mol, $M_{w,NO_3^-} = 62$ g/mol, $M_{w,SO_4^{-2}} = 96$ g/mol. 

The following table provides a summary of the stoichiometric ratios $\Phi$ for all BTEX compounds as well as for a uniform BTEX mixture. Stoichiometric ratios of other reactions and the molecular masses of the reactants for other biodegradation reactions can be found in literature, e.g. *Wiedemeier et al., (1999)*.

| **EA**  | **Benzene** | **Toluene** | **Ethylbenzene** | **Xylene** | **BTEX** |
| ------- | -----------:| -----------:| ----------------:| ----------:| --------:|
| Oxygen  | 7.5         | 9           | 10.5             | 10.5       | 9.375    |
| Nitrate | 6           | 7.2         | 8.4              | 8.4        | 7.5      |
| Sulfate | 3.75        | 4.5         | 5.25             | 5.25       | 4.6875   |

### Implementation in _mibitrans_

For the calculation in *mibitrans*, we combine all fringe-degradation reactions per ED. To calculate the total concentration of EA (as e.g. in Eq. 11), we need the (measured) concentration $C_\mathrm{EA,f}^{0}$ (transformed to amount of degradable ED) as input. This is constructed by summing the transformed contributions from all reactions:

$$
\begin{equation} \tag{18}
 C^0_{EA,f} =
\sum_{i=1}^n
\frac{C_\mathrm{EA}^{0,i}}{f_{EA:ED}^i}
=\sum_{i=1}^n
\frac{C_\mathrm{EA}^{0,i} \cdot M_{w,ED}}{\Phi_{EA:ED}^i \cdot M_{w,EA}^i}
\end{equation}
$$

Here, $n$ is the number of reactions involved. $C_\mathrm{EA}^i$ is the (measured) concentration $[g/m^3]$ of electron acceptor $i$ ($EA^i$). $f_{EA:ED}^i$ is defined in Eq. (19). $M_{w,EA}^i$ is the molecular weight $[g/mol]$ of $EA^i$. $\Phi_{EA:ED}^i$ is the stoichiometric ratio of the biodegradation reaction of $EA^i$ with the ED. $M_{w,ED}$ is the molecular weight in $g/mol$ of the ED. 

Running *mibitrans* with (core-)fringe degradation for each of the model classes (`Mibitrans`, `Anatrans`, `Bioscreen`) requires the four sets of parameters in Eq. (18) as input from the user. Any number $n$ of bimolecular reactions can be modeled. The four sets are:

- an array of (measured) EA concentrations $C_\mathrm{EA}^i$, $i=1,\ldots,n$
- an array of EA molecular weights $M_{w,EA}$, $i=1,\ldots,n$
- an array of EA stoichiometric ratios $\Phi_{EA:ED}$, $i=1,\ldots,n$
- the ED molecular weight $M_{w,ED}$

The transformed EA concentration $C_\mathrm{EA,f}(x,y,z,t)$ is calculated, alongside the ED post-degradation concentration, using $C^0_{EA,f}$ and one of the transport solutions of the model classes. The actual EA concentration distribution $C_\mathrm{EA}(x,y,z,t)$ after back-transformation is given by:

$$
\begin{equation}\tag{19}
C_\mathrm{EA}(x,y,z,t) = C_\mathrm{EA,f}(x,y,z,t) \cdot \frac{C^0_{EA,f}}{\sum_{i=1}^n C_\mathrm{EA}^{0,i}}
\end{equation}
$$

Note, that *Gutierrez-Neri et al, (2009)* uses a different procedure to create stoichiometrically identical EA and ED concentrations. They convert both concentrations to $mol e^- /L$.

The outlined approach as implemented in *mibitrans* has similarities but is more general than the concept of *Biodegradation Capacity* implemented in BIOSCREEN.  What we define as $f$ corresponds to the *Utilization Factor* in BIOSCREEN. BIOSCREEN uses oxygen, nitrate, sulfate, iron-reduction and methanogenesis as default EAs in BTEX degradation in the *Instantaneous Reaction Model* (corresponding to fringe-degradation).

There are no default input values in *mibitrans* for the EA-related parameters. The values for BTEX degradation with oxygen, nitrate and sulfate as well as the known molecular weights of the reactants are listed in the table above. But users can enter parameters for iron reduction and methanogenesis or any other reaction as well. The choice of appropriate reactants for fringe degradation depends on the circumstances.

---

## Combination with Source Superposition

We apply core-fringe degradation in *mibitrans* in combination with adapted source conditions, including source depletion and source superposition. All these adaptations to the transport setting are based on the principle of superposition. Mathematically, the construction of all concentrations are linear operations. As such, we consider it valid to combine these methods although a formal mathematical evidence is lacking (in literature). The same argumentation is adopted in the paper of *Gutierrez-Neri et al. (2009)* referring to the extension of their work to different source conditions such as source depletion and pulse-injection.
It might deserve more attention to study the physical implication of the combined approach, to which extend is it valid and meaningful to combine core-fringe degradation with source superpostion.

---

## References

Borden, R. C., and P. B. Bedient (1986). *Transport of dissolved hydrocarbons influenced by oxygen-limited biodegradation: 1. Theoretical development*, Water Resources Research, 22 (13), 1973–1982, https://doi.org/10.1029/WR022i013p01973

Borden, R. C., Bedient, P. B., Lee, M. D., Ward, C. H., & Wilson, J. T. (1986). *Transport of dissolved hydrocarbons influenced by oxygen-limited biodegradation: 2. Field application*,  Water Resources Research, 22(13), 1983–1990. https://doi.org/10.1029/WR022i013p01983

Domenico, P. A. (1987), *An analytical model for multidimensional transport of a decaying contaminant species*, Journal of Hydrology, 91 (1), 49–58, https://doi.org/10.1016/0022-1694(87)90127-2.

Gutierrez-Neri, M., Ham, P. A. S., Schotting, R. J., & Lerner, D. N. (2009). *Analytical modelling of fringe and core biodegradation in groundwater plumes*, Journal of Contaminant Hydrology, 107(1), 1–9. https://doi.org/10.1016/j.jconhyd.2009.02.007

Ham, P. A. S., Schotting, R. J., Prommer, H., & Davis, G. B. (2004). *Effects of hydrodynamic dispersion on plume lengths for instantaneous bimolecular reactions*, Advances in Water Resources, 27(8), 803–813. https://doi.org/10.1016/j.advwatres.2004.05.008

Hunkeler, D., Höhener, P., & Atteia, O. (2010). *Comments on “Analytical modelling of fringe and core biodegradation in groundwater plumes.” by Gutierrez-Neri et al. in J. Contam. Hydrol. 107: 1–9*, Journal of Contaminant Hydrology, 117(1), 1–6. https://doi.org/10.1016/j.jconhyd.2010.06.009

Koussis, A. D., Pesmajoglou, S., & Syriopoulou, D. (2003). *Modelling biodegradation of hydrocarbons in aquifers: When is the use of the instantaneous reaction approximation justified?* Journal of Contaminant Hydrology, 60(3), 287–305. https://doi.org/10.1016/S0169-7722(02)00083-9

Wiedemeier, T., H. Rifai, C. J. Newell, and J. T. Wilson (1999). *Natural attenuation of fuels and chlorinated solvents in the subsurface*, John Wiley and Sons, Inc., New York, NY (United States), https://doi.org/10.1002/9780470172964
