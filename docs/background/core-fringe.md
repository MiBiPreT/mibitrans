# Core-fringe Degradation

## Background

Reactive behavior of contaminants in the context of biodegradation is typically divided into two categories depending on the location at which it occurs: in the plume interior (core) or at the plume fringe. 

In biodegradation reactions of petroleum-hydrocarbons, the contaminants act as electron donor (ED) and their consumtion requires availability of electron acceptors (EA), such as oxygen, nitrate, or iron (III).

Processes such as aerobic respiration, denitrification, and sulphate reduction are reflected through reactions taking place at the plume fringes. Within the plume, electron acceptors such as oxygen and nitrate are quickly consumed. Supply of electron acceptors from background groundwater into the plume is limited by dispersion at the plume fringes.

Plume core degradation is the result of anaerobic processes involving manganese reduction, iron reduction sulphate reduction and methanogenesis. Electron acceptors for these processes are available for overall plume degradation, but reactions are generally slow. 

Both degradation processes can be included to a reactive transport model using different mathematical approaches. Core degradation can be reflected through linear decay. Mathematically, the process is directly included in the ADE formulation and the magnitude of the decay is controlled by the decay rate $\mu$. Fringe-degradation can be included through superposition of the solution of the ADE (details specified below).

The idea of fringe-degradation in transport models goes back to *Borden et al.* (1986). The concept was included in the BIOPLUME software and later in the BIOSCREEN software as the *instantaneous reaction* model. Though, no analytical derivation of the approach was published until the paper of *Ham et al. (2004)* who presented a solution for steady state plumes. 

*Gutierrez-Neri et al., (2009)* first presented an analytical approach combining both reactive processes, core and fringe degradation, in contaminant plume modeling. *Hunkeler et al., (2010)* suggested a correction to parts of the solution. We make use of this corrected analytical model of the core-fringe degradation approach for implementation in `mibitrans`.

---

## Fringe-degradation

### Concept

We assume that the bimolecular reaction between the EA (e.g. oxygen or nitrate) and the ED (contaminants) is rapid compared to the groundwater flow velocity. Then, EA concentrations are the only limiting factor and EA and ED cannot co-exist.

The mathematical concept to derive the concentration of the contaminants left after reaction with available EA is based on superposition. Shortly said, the concentration of EA and ED potentially available for a reaction are determined and the resulting contaminant concentration is the result of the differences.

Total concentrations of EA and ED prior to degradation, $C_{EA}^T$ and  $C_{ED}^T $, can be determinded conceptually from solving the non-reactive ADE, i.e. using one of the three transport models presented in section *Reactive Transport Theory*. *Borden et al.* (1986) used a numerical model of the 2D-ADE for a non-degrading, non-reactive tracer to model transport of both electron donor (ED) and electron acceptor (EA), in their case oxygen.

The ED concentration post-degradation $C_{ED}$ can be inferred from superposition, under the assumption that velocity field and transport coefficients are the same:

$$
\begin{equation}\tag{1}
C_{ED} = C_{ED}^T - \frac{C_{EA}^T}{f} 
\end{equation}
$$

where $f$ is the mass ratio of EA to ED consumed in the biodegradation reaction. $f$ captures how many $mol$ of ED can be degraded with $1mol$ of EA depending on the reaction stoichiometry. This is further elaborated on for the contaminants of interest further below in the subsection *Biodegradation stoichiometry*.

### Assumptions

This conceptual model comes with several assumptions:

- reaction between the EA and ED is rapid compared to the groundwater flow velocity
- velocity fields and transport coefficients, especially retardation are the same for ED and EA
- in the presence of multiple EA species, there is no preference in the order of EA consumptions
- in the presence of multiple ED (and EA), there is no preference for a specific pair of ED and EA

*Koussis et al. (2003)* investigated the validity of the fringe-degradation concept (*instantaneous reaction*), through theoretical analysis and numerical modelling. They concluded that it is generally valid except near the source zone or during initial plume development. The analysis of *Ham et al. (2004)* highlighted further boundary values and limitations of the approach: for the derivation of the solution, continuous injection is assumed at the origin $C(x=0,y=0) = C_0$. The solution is constructed for steady state plumes. For transient cases, the approach is only formally valid where the retardation factor of the ED is equal to that of the EA. 

## Implementation of core-fringe degradation

We outline the construction of the contaminant concentration under core-fringe-degradation from Eq. (1) using the `Bioscreen` transport model. This is based on the analytical equation of *Domenico (1987)* allowing us to follow the lines of *Hunkeler et al., (2010)*. However, the concept of fringe-degradation is also implemented in the `Anatrans` and `Mibitrans` transport model classes. We follow the notation of *Hunkeler et al., (2010)* and *Gutierrez-Neri et al., (2009)* but adapt it to the specific choice of variable names and boundary condition definition, as well as extending it to 3D. For details on the derivation, we refer to *Hunkeler et al., (2010)* and *Gutierrez-Neri et al., (2009)*.

Starting from Eq. (1) and simplifying to $f=1$, we combine the concentration of EAs with the concentration of contaminants acting as EDs. We take into account that the concentration of EDs also undergo linear decay at a degradation rate $\mu$ reflecting core-degradation during transport. This is not the case for the EA's. The equation for  concentration of contaminants post-degradation reads:

$$
\begin{equation}\tag{2}
C_{ED}(x,y,z,t) = 
\max{\left( C^T_{ED}\cdot \left(F_0(x,\mu) \cdot \hat F_1(x,\mu,t)/F_1(x,t) + \frac{C^0_{EA}}{C^0_{ED}}\right) - C^0_{EA}~;~ 0\right)}    
\end{equation}
$$

Note, that the concentration of contaminants post-degradation $C_{ED}^T$ becomes zero when the initial concentration of electron acceptors $C^0_{EA}$ is larger than the calculated difference in pre-degradation concentrations reflecting an abundance of EAs.

Here $C^0_{ED}$ and $C^0_{EA}$ are the initial concentrations of ED and EA, respectively. The $F_i$ represent the individual terms of the transport solution (compare with the *Domenico* solution in section *Reactive Transport Theory*):

$$
\begin{equation}\tag{3}
F_0(x,\mu) = \exp{\left( \frac{x(1-P)}{2\alpha_x} \right)}
\end{equation}
$$

$$
\begin{equation}\tag{4}
F_1(x,t) = \text{erfc}\left(\frac{x-vt}{2\sqrt{\alpha_x vt}} \right)
\end{equation}
$$

$$
\begin{equation}\tag{5}
\hat F_1(x,\mu,t) = \text{erfc}\left(\frac{x-vtP}{2\sqrt{\alpha_x vt}} \right)
\end{equation}
$$

with $P=\sqrt{(1+4\mu\alpha_x/v)}$. The terms including $P$, are impacted by degradation. In case of no decay ($\mu = 0$) , $P$ reduced to $1$, and subsequently, $F_0(\mu=0) = 1$ and $\hat F_1 = F_1$.

$C^T_{ED}$ reflects the concentration of ED invariant to degradation (similar to a conservative tracer):

$$
\begin{equation}\tag{6}
C^T_{ED} = \frac{C^0_{ED}}{8}\cdot F_1(x,t) \cdot F_2(x,y) \cdot F_3(x,z)
\end{equation}
$$

with 

$$
\begin{equation}\tag{7}
F_2(x,y) = \left[ \text{erf}\left(\frac{y + Y}{2 \sqrt{\alpha_yx}}\right) - \text{erf}\left( \frac{y - Y}{2\sqrt{\alpha_yx}} \right) \right]
\end{equation}
$$

$$
\begin{equation}\tag{8}
F_3(x,z) = \left[ \text{erf}\left(\frac{z + Z}{2 \sqrt{\alpha_zx}}\right) - \text{erf}\left( \frac{z - Z}{2\sqrt{\alpha_zx}} \right) \right]
\end{equation}
$$

---

## Biodegradation stoichiometry

As is, equation (1) is only valid if 1g of EA is used to degrade 1g of ED, which is not the case in any degradation reaction.
For any equation relating EA and ED concentrations to be valid, there has to be unit stoichiometry.
In case of BIOSCREEN, this is encapsuled in the Biodegradation Capacity (BC). 
Here electron acceptor concentrations are divided by their respective utilization factor, which is the mass ratio in the biodegradation reaction between the specific EA and ED. i.e. grams of EA required to degrade 1g of ED.
As BIOSCREEN is specifically designed for modelling BTEX degradation, the mass ratio for an EA is the average between B, T, E and X. 
By summing the values for each EA, one gets the BC, which expresses EA concentrations in the form of concentration of degradable ED.
The approach taken by Gutierrez-Neri et al. (2009) instead considers $C_{ED}$ and $C_{EA}$ in mol electrons per unit of volume.
This then also causes unit stoichiometry, as for each electron donated, an electron is accepted.
Conversion to mol electrons per volume is achieved by considering the half-reactions of the ED and EA. 

---

## Implementation to _mibitrans_

While *Gutierrez-Neri et al. (2009)* and *Hunkeler et al. (2010)* use the *Domenico, (1987)* solution for the core-fringe model, the governing principles apply to the exact (Mibitrans) solution as well.
However, due to the integral involved in the exact solution, it does not resolve to the form of equation 2, like the fully analytical solutions would.
Instead, _mibitrans_ uses the implemented transport equations as is, and calculates ED and EA concentrations as follows:

$$ \tag{8}
C_{ED}(x,y,t)  = \operatorname{max} \left[F_{ED}(x,y,t) -  \left(C_{0,EA} - F_{EA}(x,y,t)\right),0 \right] \\
$$

$$ \tag{9}
C_{EA}(x,y,t)  = \operatorname{max} \left[  \left(C_{0,EA} - F_{EA}(x,y,t) \right) - F_{ED}(x,y,t),0 \right]
$$

Here, $F$ is the `Mibitrans`, `Anatrans` or `Bioscreen` model equation, as described in the `Model implementations` section of the documentation.
$F_{ED}$ uses the source concentration of the ED and the input decay rate.
$F_{EA}$ uses the source concentration of the EA and does not decay.

Four additional parameters are needed for this implementation of fringe degradation; electron acceptor concentrations ($C_{EA}^i$), electron acceptor molar weights ($mw_{EA}$), electron acceptor stoichiometric ratio ($\Phi_{EA:ED}$) and electron donor molar weight.
Where $\Phi_{EA:ED}$ is referring to stoichiometry of EA:ED of the entire (not half) biodegradation reaction.
Parameters for any number electron acceptors can be given, which are transformed based on the stoichiometric parameters given and subsequently summed to obtain a single $C_{0,EA}$.
Then, for any n amount of electron acceptors, the EA concentration expressed as the concentration of ED it can degrade is

$$ \tag{10}
C_{0,EA} =
\sum_{i=1}^n
\frac{C_{EA}^i \cdot mw_{ED}}{\Phi_{EA:ED}^i \cdot mw_{ea}}
$$

After calculation concentration distribution of $C_{ED}(x,y,t)$ and $C_{EA}(x,y,t)$, concentrations of electron acceptors are converted back to their initial units as
$C_{EA}^*(x,y,t) = C_{EA}(x,y,t) \frac{C_{0,EA}}{\sum_{i=1}^n C_{EA}^i}$. $C_{EA}^*(x,y,t)$ represents the sum of electron acceptor concentrations in $g/m^3$.

Take the biodegradation reactions of oxygen, nitrate and sulphate for benzene:

$$ \tag{11}
C_6H_6 + 7.5O_2 \to 6CO_2 + 3H_2O
$$

$$\tag{12}
6NO_3^- + 6H^+ + C_6H_6 \to 6CO_2 + 6H_2O + 3N_2
$$

$$\tag{13}
7.5H^+ + 3.75SO_4^{2-} + C_6H_6 \to 6CO_2 + 3.75H_2S + 3H_2O
$$

Values for $\Phi_{EA:ED}^i$ are $7.5$, $6$ and $3.75$ respectively. 
Values for other biodegradation reactions are often available in literature.

---

## (Source) superposition

The paper of *Gutierrez-Neri et al. (2009)* mentions different source conditions (source depletion, pulse-injection), but does not involve multiple source zones (source-superposition), as implemented in _mibitrans_. As both core-fringe degradation and multiple source zones are based on the principle of superposition, and are linear. Therefore, it can be argued that (at least in the mathematical sense), it is valid to combine these methods. However, no mathematical evidence to support this has been found in literature.

---

## References

Borden, R. C., Bedient, P. B., Lee, M. D., Ward, C. H., & Wilson, J. T. (1986). Transport of dissolved hydrocarbons influenced by oxygen-limited biodegradation: 2. Field application. Water Resources Research, 22(13), 1983–1990. https://doi.org/10.1029/WR022i013p01983

Domenico, P. A., *An analytical model for multidimensional transport of a decaying contaminant species*, Journal of Hydrology, 91 (1), 49–58, doi:10.1016/0022-1694(87)90127-2, 1987.

Gutierrez-Neri, M., Ham, P. A. S., Schotting, R. J., & Lerner, D. N. (2009). Analytical modelling of fringe and core biodegradation in groundwater plumes. Journal of Contaminant Hydrology, 107(1), 1–9. https://doi.org/10.1016/j.jconhyd.2009.02.007

Ham, P. A. S., Schotting, R. J., Prommer, H., & Davis, G. B. (2004). Effects of hydrodynamic dispersion on plume lengths for instantaneous bimolecular reactions. Advances in Water Resources, 27(8), 803–813. https://doi.org/10.1016/j.advwatres.2004.05.008

Hunkeler, D., Höhener, P., & Atteia, O. (2010). Comments on “Analytical modelling of fringe and core biodegradation in groundwater plumes.” by Gutierrez-Neri et al. in J. Contam. Hydrol. 107: 1–9. Journal of Contaminant Hydrology, 117(1), 1–6. https://doi.org/10.1016/j.jconhyd.2010.06.009

Koussis, A. D., Pesmajoglou, S., & Syriopoulou, D. (2003). Modelling biodegradation of hydrocarbons in aquifers: When is the use of the instantaneous reaction approximation justified? Journal of Contaminant Hydrology, 60(3), 287–305. https://doi.org/10.1016/S0169-7722(02)00083-9
