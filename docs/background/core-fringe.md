# Core-fringe Degradation

## Background

Reactive behavior of contaminants in the context of biodegradation is typically divided into two categories depending on the location at which it occurs: in the plume interior (core) or at the plume fringe. 

In biodegradation reactions of petroleum-hydrocarbons, the contaminants act as electron donor (ED) and their consumtion requires availability of electron acceptors (EA), such as oxygen, nitrate, or iron (III).

Processes such as aerobic respiration, denitrification, and sulphate reduction are reflected through reactions taking place at the plume fringes. Within the plume, electron acceptors such as oxygen and nitrate are quickly consumed. Supply of electron acceptors from background groundwater into the plume is limited by dispersion at the plume fringes.

Plume core degradation is the result of anaerobic processes involving manganese reduction, iron reduction sulphate reduction and methanogenesis. Electron acceptors for these processes are available for overall plume degradation, but reactions are generally slow. 

Both degradation processes can be included to a reactive transport model using different mathematical approaches. Core degradation can be reflected through linear decay. Mathematically, the process is directly included in the ADE formulation and the magnitude of the decay is controlled by the decay rate $\mu$. Fringe-degradation can be included through superposition of the solution of the ADE (details specified below).

The idea of fringe-degradation in transport models goes back to *Borden and Bedient (1986)*, who used a numerical model of the 2D-ADE and focussed on oxygen as EA *(Borden et al, 1986)*. The concept was included in the BIOPLUME software and later in the BIOSCREEN screening tool as the *instantaneous reaction* model. Though, no analytical derivation of the approach was published until the paper of *Ham et al. (2004)* who presented a solution for steady state plumes. 

*Gutierrez-Neri et al., (2009)* first presented an analytical approach combining both reactive processes, core and fringe degradation, in contaminant plume modeling. *Hunkeler et al., (2010)* suggested a correction to parts of the solution. We make use of this corrected analytical model of the core-fringe degradation approach for implementation in `mibitrans`.

---

## Fringe-degradation

### Concept

We assume that the bimolecular reaction between the EA (e.g. oxygen or nitrate) and the ED (contaminants) is rapid compared to the groundwater flow velocity. Then, EA concentrations are the only limiting factor and EA and ED cannot co-exist.

The concentration of the contaminants (ED) after fringe degradation is obtained by superposition. Specifically, the available concentration of EA are subtracted from the ED concentration distribution taking into account the stoichiometric factors. 

$$
\begin{equation}\tag{1}
    C^\text{F}_\mathrm{ED} = \max\left\{ C_\mathrm{ED}^T - \frac{C_\mathrm{EA}^T}{f}~;~0 \right\}
\end{equation}
$$

Here, $C_{EA}^T$ and $C_{ED}^T $ are total concentrations of EA and ED prior to degradation. Both can be determined from solving the non-reactive ADE, i.e. using one of the three transport model classed implemented in *mibitrans* (section *Reactive Transport Theory*). The formulation ensures non-negative concentrations as $C_\mathrm{ED} = 0$ in case of abundant EA concentrations.

Here $f$ is the mass ratio of EA to ED consumed in the biodegradation reaction. $f$ captures how many $mol$ of ED can be degraded with $1mol$ of EA depending on the reaction stoichiometry. Specifics of the reaction stoichiometry for BTEX as used in *mibitrans* by default are specified below in subsection *Biodegradation stoichiometry*.

### Assumptions

This conceptual model comes with several assumptions:

- reaction between the EA and ED is rapid compared to the groundwater flow velocity
- velocity fields and transport coefficients, especially retardation are the same for ED and EA
- in the presence of multiple EA species, there is no preference in the order of EA consumptions
- in the presence of multiple ED (and EA), there is no preference for a specific pair of ED and EA

*Koussis et al. (2003)* investigated the validity of the fringe-degradation concept (*instantaneous reaction*), through theoretical analysis and numerical modelling. They concluded that it is generally valid except near the source zone or during initial plume development. The analysis of *Ham et al. (2004)* highlighted further boundary values and limitations of the approach: for the derivation of the solution, continuous injection is assumed at the origin $C(x=0,y=0) = C_0$. The solution is constructed for steady state plumes. For transient cases, the approach is only formally valid where the retardation factor of the ED is equal to that of the EA. 

---

## Core-fringe degradation

The same concept of superposition is applied to construct the concentration of the contaminants (ED) after core-fringe degradation. The difference from Eq. (1) is that we do not use the total concentration of ED invariant to degradation, but the ED concentration subject to core degradation, ie with linear decay: 

$$
\begin{equation}\tag{2}
C^\text{CF}_{ED}(x,y,z,t)  = \max \left\{ C^\text{C}_{ED}(x,y,z,t) -  \frac{C_\mathrm{EA}^T}{f}~;~0 \right\} 
\end{equation}
$$

Similarly, we can construct the concentration distributions of EA after fringe degradation:

$$
\begin{equation}\tag{3}
 C_\mathrm{EA} = \max\left\{ \frac{C_\mathrm{EA}^T}{f} - C_\mathrm{ED}^C~;~0 \right\}
\end{equation}
$$

### Implementation in *mibitrans*

The principle is implemented for all three model classes in *mibitrans*. In each case, concentrations $C^\text{C}_{ED}$ and $C_\mathrm{EA}^T$ are determined using the solution of the respective model class. For the closed form equations of the `Bioscreen` and `Anatrans` model classes simplifications in the equations would be possible, following the lines of *Gutierrez-Neri et al., (2009)* and *Hunkeler et al., (2010)*, who based their derivation on the model of *Domenico, (1987)*. However, the integral form of the exact solution implemented in the `Mibitrans` model class prevents the application of these simplifications. Consequently, concentrations of ED's and EA's pre-degradation ($C^\text{C}_{ED}$ and $C_\mathrm{EA}^T$) are explicitly calculated and we use superposition to calculate concentrations post-degradation as specified in Eqs. (2) and (3).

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
 C_\mathrm{EA}^T = C^0_\mathrm{EA} - \frac{C^0_\mathrm{EA}}{8}\cdot F_1(x,t) \cdot F_2(x,y) \cdot F_3(x,z)
\end{equation}
$$

Substituting the specific forms of the concentrations (Eqs. 8 and 11) into Eq. (2) results in the following (for simplification, we assume the non-negative case):

$$
\begin{align}
C^\text{CF}_{ED}(x,y,z,t)  
 & = \frac{C^0_\mathrm{ED}}{8}\cdot F_0\cdot \hat F_1 \cdot F_2 
\cdot F_3- \frac{1}{f}\left(C_\mathrm{EA,0} - 
\frac{C^0_\mathrm{EA}}{8}\cdot F_1\cdot F_2 \cdot F_3\right)\nonumber\\
 & = C^\text{T}_{ED}(x,y,z,t) \left( 
\frac{F_0\cdot \hat F_1}{F_1} + \frac{1}{f}\frac{C^0_\mathrm{EA}}{C^0_\mathrm{ED}}\right) - \frac{1}{f}C^0_\mathrm{EA}\tag{12}
\end{align}
$$

where we made use of the total concentration of ED (Eq. 4). For $f=1$, Eq. (12) corresponds to the part of equation 7 of *Hunkeler et al., (2010)* considering the part where ED is in excess of EA.

---

## Biodegradation stoichiometry

In biodegradation reactions of hydrocarbons reaction stoichiometry is hardly ever 1:1 and thus $f\neq 1$. Fringe degradation reactions typically include multiple ED (such as BTEX) and the three EAs oxygen, nitrate and sulfate. 

As example we list here the fringe-degradation reactions of benzene:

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

For a single reaction, $f$, as needed in Eq. (2), results from relating molecular weights $M_{w}$ and the stoichiometric ratio $\Phi$ of the entire (not half) biodegradation reaction:

$$
\begin{equation}\tag{16}
f = \frac{\Phi_{EA:ED} M_{w,EA}}{M_{w,ED}} 
\end{equation}
$$

$C^0_{EA}$ in Eq. (2) reflects the (measured) concentration  of the particular EA. $\frac{C^0_{EA}}{f}$ then expresses the concentration of electron acceptor as the amount of electron donor it is able to degrade. 

For the example of Benzene degradation, the stoichiometric ratios $\Phi_{EA:ED}$ of the reactions are $7.5$ for oxygen, $6$ for nitrate and $3.75$ for sulfate. Find a summary of the stoichiometric ratios for all BTEX compounds as well as for a uniform BTEX mixture in the Table below. Values for other biodegradation reactions can be found in literature, eg *Wiedemeier, (1999)*.

**Stoichiometric mass ratios $f_{EA:ED}$ of coupled redox reactions of BTEX and EA, based on *Wiedemeier et al., (1999)*.**

| **EA**  | **Benzene** | **Toluene** | **Ethylbenzene** | **Xylene** | **BTEX** |
| ------- | -----------:| -----------:| ----------------:| ----------:| --------:|
| Oxygen  | 3.1         |             |                  |            | 3.14     |
| Nitrate | 4.8         |             |                  |            | 4.9      |
| Sulfate | 4.6         |             |                  |            | 4.7      |

For the calculation in *mibitrans*, we combine all three biodegradation reactions. Since $ \frac{C^0_{EA}}{f}$, the concentration of all electron acceptors expressed as the amount of electron donor they can degrade, depends on the individual (measured) EA concentration, $f$ becomes a placeholder for the sum:

$$
\begin{equation} \tag{17}
   \frac{C^0_{EA}}{f} = \sum_{i=1}^n \frac{C_{EA}^i}{f_{EA:ED}^i} = \sum_{i=1}^n \frac{C_{EA}^i \cdot M_{w,ED}}{\Phi_{EA:ED}^i \cdot M_{w,EA}^i}
\end{equation}
$$

$n$ is the number of reactions involved. $C_{EA}^i$ is the (measured) concentration $[g/m^3]$ of electron acceptor $i$ ($EA^i$). $f_{EA:ED}^i$ is the stoichiometric mass ratio of the particular reaction. $M_{w,EA}^i$ the molecular weight in $g/mol$ of $EA^i$. $\Phi_{EA:ED}^i$ is the stoichiometric ratio of the biodegradation reaction of $EA^i$ with the ED. $M_{w,ED}$ is the molecular weight in $g/mol$ of the ED. 

The outlined approach as implemented in *mibitrans* is similar to the concept of *Biodegradation Capacity* used in BIOSCREEN with $f$ corresponding to \textit{utilization factors}. *Gutierrez-Neri et al (2009)* uses a different procedure to create stoichiometrically identical EA and ED concentrations. They convert both concentrations to $mol \;e^- /L$. 


### Implementation to _mibitrans_

Four additional sets of parameters are needed for running any of the transport model classes in *mibitrans* with (core-)fringe degradation:

- (measured) electron acceptor concentrations $C_{EA}^i$
- electron acceptor molar weights $M_{w,EA}$
- electron acceptor stoichiometric ratio $\Phi_{EA:ED}$
- electron donor molar weight $M_{w,ED}$

The use decides on the set of reactions to include by defining the input values. Four arrays each of length $n$ (reflecting the number of reactions) contain the four listed parametersof the fringe degradation reaction. Internally, the value of $\frac{C^0_{EA}}{f}$ is calculated using Eq. (17) as single input reflecting the concentration of all electron acceptors expressed as the amount of electron donor they can degrade.

After calculating the concentration distribution of the contaminant $C_{ED}(x,y,t)$ and the electron acceptors $C_{EA}(x,y,t)$ post-degradatoin, concentrations of electron acceptors are converted back to their initial units as $C_{EA}^*(x,y,t) = C_{EA}(x,y,t) \frac{C_{0,EA}}{\sum_{i=1}^n C_{EA}^i}$. $C_{EA}^*(x,y,t)$ represents the sum of electron acceptor concentrations in $g/m^3$.



---

## Source superposition

We apply core-fringe degradation in *mibitrans* in combination with adapted source conditions, including source depletion and source superposition. All these adaptations to the transport setting are based on the principle of superposition. Mathematically, the construction of all concentrations are linear operations. As such, we consider it valid to to combine these methods although a formal mathematical evidence is lacking (in literature). The same argumentation is adopted in the paper of *Gutierrez-Neri et al. (2009)* referring to the extension of their work to different source conditions such as source depletion and pulse-injection.

---

## References

Borden, R. C., and P. B. Bedient (1986). *Transport of dissolved hydrocarbons influenced by oxygen-limited biodegradation: 1. Theoretical development*, Water Resources Research, 22 (13), 1973–1982, https://doi.org/10.1029/WR022i013p01973

Borden, R. C., Bedient, P. B., Lee, M. D., Ward, C. H., & Wilson, J. T. (1986). *Transport of dissolved hydrocarbons influenced by oxygen-limited biodegradation: 2. Field application*,  Water Resources Research, 22(13), 1983–1990. https://doi.org/10.1029/WR022i013p01983

Domenico, P. A. (1987), *An analytical model for multidimensional transport of a decaying contaminant species*, Journal of Hydrology, 91 (1), 49–58, doi:10.1016/0022-1694(87)90127-2.

Gutierrez-Neri, M., Ham, P. A. S., Schotting, R. J., & Lerner, D. N. (2009). *Analytical modelling of fringe and core biodegradation in groundwater plumes*, Journal of Contaminant Hydrology, 107(1), 1–9. https://doi.org/10.1016/j.jconhyd.2009.02.007

Ham, P. A. S., Schotting, R. J., Prommer, H., & Davis, G. B. (2004). *Effects of hydrodynamic dispersion on plume lengths for instantaneous bimolecular reactions*, Advances in Water Resources, 27(8), 803–813. https://doi.org/10.1016/j.advwatres.2004.05.008

Hunkeler, D., Höhener, P., & Atteia, O. (2010). *Comments on “Analytical modelling of fringe and core biodegradation in groundwater plumes.” by Gutierrez-Neri et al. in J. Contam. Hydrol. 107: 1–9*, Journal of Contaminant Hydrology, 117(1), 1–6. https://doi.org/10.1016/j.jconhyd.2010.06.009

Koussis, A. D., Pesmajoglou, S., & Syriopoulou, D. (2003). *Modelling biodegradation of hydrocarbons in aquifers: When is the use of the instantaneous reaction approximation justified?* Journal of Contaminant Hydrology, 60(3), 287–305. https://doi.org/10.1016/S0169-7722(02)00083-9

Wiedemeier, T., H. Rifai, C. J. Newell, and J. T. Wilson (1999). *Natural attenuation of fuels and chlorinated solvents in the subsurface*, John Wiley and Sons, Inc., New York, NY (United States), https://doi.org/10.1002/9780470172964
