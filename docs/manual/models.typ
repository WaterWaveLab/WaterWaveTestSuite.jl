// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Two waves with a known answer <models>

A comparison is only as good as its reference. Most examples of this book follow one of two waves whose answer fits on one line. This chapter says what they mean in water and proves their formulas. The usual equations for real waves stand in the same form in #link("https://waterwavelab.org/docs/WaterWaveBase/models.html")[WaterWaveBase], and #link("https://waterwavelab.org/docs/WaterWaveBenchmarks/")[WaterWaveBenchmarks] holds exact waves of nonlinear equations.

#model("standing")

*Where it comes from.* Following the linear deep-water standing-wave formulation traced to Poisson in 1818 by #cite(<Craik2004>,form:"prose",supplement:[pp. 6–7]) and presented in #cite(<Dean1991>,form:"prose",supplement:[pp. 86–87]), let $k>0$ and $a>0$. The potential $Φ=a sqrt(g\/k) v e^(k z) cos(k x)$ solves the Laplace equation, because two derivatives in $x$ bring the factor $-k^2$ and two in $z$ the factor $k^2$. It vanishes far below the surface. In linear theory the surface $η=a q cos(k x)$ rises at the speed $Φ_z$ taken at $z=0$, and there $Φ$ falls at the rate $g η$. A derivative with respect to time in seconds is $sqrt(g k)$ times the one with respect to $t$. The factor $cos(k x)$ stands on both sides of the two conditions, and they read
$ a sqrt(g k) thin (dif q)/(dif t)=a k sqrt(g/k) thin v, quad a sqrt(g/k) sqrt(g k) thin (dif v)/(dif t)=-a g thin q. $
Since $k sqrt(g\/k)=sqrt(g k)$ and $sqrt(g\/k) sqrt(g k)=g$, they are the equations above. For a swell with a period of ten seconds the unit of time $1\/sqrt(g k)$ is $10\/(2π)$, about 1.6 seconds.

*Its answer.* The two equations are $dif Z\/dif t=-i Z$ for $Z=q+i v$. The derivative of $Z e^(i t)$ is zero, so $Z(t)=Z(0)e^(-i t)$ and there is no other solution. The factor has modulus one. Hence $abs(Z)^2=q^2+v^2$ stays constant.

#model("transport")

*Its answer.* By the method of characteristics for the one-way linear hyperbolic wave equation (see #cite(<Whitham1974>,form:"prose",supplement:[p. 6]) and #cite(<LeVeque2002>,form:"prose",supplement:[pp. 17–18])), a smooth function $H_0 (x-t)$ has $H_t=-H'_0 (x-t)$ and $H_x=H'_0 (x-t)$, so it solves the equation. Conversely the derivative of $H(ξ+t,t)$ with respect to $t$ is $H_x+H_t=0$. The depth keeps its initial value along each line $x=ξ+t$, and no other solution exists. After a whole number of time units the values have moved by as many cells. In @tank the solver and the reference use only this shift, which has a meaning for a pulse with sharp edges as well.
