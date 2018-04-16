author: 章严
title: alpha 和 alphat 的计算
categories:
  - OpenFOAM
  - 代码分析
tags:
  - alpha计算
  - 热物理库  
typora-root-url: ..
typora-copy-images-to: ..\album
mathjax: true
date: 2018-03-15 22:38:01
---
alpha 和 alphat 的计算
<!--more-->
# 背景知识
- $\nu$ 运动粘度 kinematic viscosity 单位是 [m^2/s]
- $\mu$ 动力粘度 dynamic viscosity 单位是 [kg/(m*s)]
- $\alpha$ 焓的扩散系数 Thermal diffusivity of enthalpy 单位同 $\mu$，即 [kg/(m*s)] ，$\alpha=\frac{\lambda}{C_p}$
- $\kappa$（OF中用这个） 即 $\lambda$（某些文献用这个） 导热系数（温度的扩散系数） Thermal conductivity [W/(m*K)] 
- $P_r=\frac{\nu}{D_t}$  动量扩散系数$\nu$ 和 热扩散系数$D_t$ 之比 $D_t=\frac{\lambda}{\rho C_p}$，这里是指焓的扩散系数。因此$P_r=\frac{\nu}{D_t}=\frac{\nu}{\lambda/(\rho C_p)}=\frac{\mu}{\lambda /C_p}=\frac{\mu}{\alpha}$
- $L_e=\frac{D_t}{D_k}$ 热扩散速度$D_t$ 和 质量扩散系数 之比
- $S_c=\frac{\nu}{D_k}$ 动量扩散系数$\nu$ 和 质量扩散系数 之比
  假设 $P_r=1$，可以得到 $\lambda=\mu C_p$，又有 $\alpha=\mu$
  假设 $L_e=1$，可以得到 $D_k=\frac{\lambda}{\rho C_p}$
  假设 $S_c=1$，可以得到 $D_k=\nu$
## OF定义
`moleWeight_` 可以由函数 `W()` 获取，单位是 [kg/kmol]
`cp` 单位是 [J/(kmol*K)]
`C_p=\frac{cv}{W}` 单位是 [J/(kg*K)]，这是教材上的一般用法。
`h_s` 单位是 [J/kmol]
`H_s` 单位是 [J/kg]

# alpha 和 alphat 的计算
本文代码几乎全部在 `/src/thermophysicalModels` 文件夹下。

代码在  [/basic/psiThermo/hePsiThermo.C](https://cpp.openfoam.org/v3/a09892_source.html) 中：

```C++
forAll(TCells, celli)
{
    const typename MixtureType::thermoType& mixture_ =
        this->cellMixture(celli);
    TCells[celli] = mixture_.THE
    (
        hCells[celli],
        pCells[celli],
        TCells[celli]
    );
    psiCells[celli] = mixture_.psi(pCells[celli], TCells[celli]);
    muCells[celli] = mixture_.mu(pCells[celli], TCells[celli]);
    alphaCells[celli] = mixture_.alphah(pCells[celli], TCells[celli]);
}
```



[/specie/transport/sutherland/sutherlandTransportI.H](https://cpp.openfoam.org/v3/a10311_source.html)

```C++
template<class Thermo>
inline Foam::scalar Foam::sutherlandTransport<Thermo>::alphah
(
    const scalar p,
    const scalar T
) const
{
    return kappa(p, T)/this->Cp(p, T);
}
```



[RASModel.H](https://cpp.openfoam.org/v3/a10648_source.html)

```C++
virtual tmp<volScalarField> alphaEff() const
{
return thermo().alphaEff(alphat());
}
```



[heThermo.C](https://cpp.openfoam.org/v3/a09887_source.html)



```C++
template<class BasicThermo, class MixtureType>
Foam::tmp<Foam::volScalarField>
Foam::heThermo<BasicThermo, MixtureType>::alphaEff
(
    const volScalarField& alphat
) const
{
    tmp<Foam::volScalarField> alphaEff(this->CpByCpv()*(this->alpha_ + alphat));
    alphaEff().rename("alphaEff");
    return alphaEff;
}
其中理想气体的 CpByCpv 等于 1
```

这里的 `alpha_` 是层流的，另外`alpha()`函数会返回`alpha_`，通过修改`aloha()`函数也能更新`alpha_`。



`alphat()`在哪里计算？

[KEpsilon.H](https://cpp.openfoam.org/v3/a10636_source.html)

```C++
//- Return the turbulence thermal diffusivity
virtual tmp<volScalarField> alphat() const
{
return alphat_;
}
```

[KEpsilon.C](https://cpp.openfoam.org/v3/a10635_source.html)在构造函数里边：

```C++
mut_ = Cmu_*rho_*sqr(k_)/epsilon_;
alphat_ = mut_/Prt_;
```