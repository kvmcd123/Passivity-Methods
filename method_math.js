const methodMath = {
  'KYP / LMI': {
    equations: [
      String.raw`V=\tfrac12x^{\mathsf T}Px,\quad w=u^{\mathsf T}y-\tfrac{\epsilon}{2}\|u\|^2-\tfrac{\rho}{2}\|y\|^2,\quad P\succ0`,
      String.raw`\dot V=x^{\mathsf T}P(Ax+Bu)=\tfrac12x^{\mathsf T}(A^{\mathsf T}P+PA)x+x^{\mathsf T}PBu`,
      String.raw`Q=\begin{bmatrix}-A^{\mathsf T}P-PA-\rho C^{\mathsf T}C&C^{\mathsf T}-PB-\rho C^{\mathsf T}D\\C-B^{\mathsf T}P-\rho D^{\mathsf T}C&D+D^{\mathsf T}-\epsilon I-\rho D^{\mathsf T}D\end{bmatrix}\succeq0`,
      String.raw`2(w-\dot V)=\begin{bmatrix}x\\u\end{bmatrix}^{\mathsf T}Q\begin{bmatrix}x\\u\end{bmatrix}`
    ],
    example: [
      String.raw`A=\begin{bmatrix}0&1\\-2&-3\end{bmatrix},\quad B=\binom01,\quad C=\begin{bmatrix}1&0\end{bmatrix},\quad G(s)=D+\frac1{s^2+3s+2},\quad\epsilon=0`,
      String.raw`D=\tfrac12:\quad P=\begin{bmatrix}3&1\\1&1\end{bmatrix},\quad \rho^*=2;\qquad D=0:\quad \frac{2\mathrm{Re}G(j\omega)}{|G(j\omega)|^2}=4-2\omega^2\to-\infty`
    ]
  },
  'Frequency-domain inequality': {
    equations: [
      String.raw`G(s)=C(sI-A)^{-1}B+D,\qquad G(j\omega)+G(j\omega)^*-\epsilon I-\rho G(j\omega)^*G(j\omega)\succeq0\quad\forall\omega\in\mathbb R`,
      String.raw`\text{SISO},\ \epsilon=0:\quad \rho\leq\inf_{\omega:G(j\omega)\ne0}\frac{2\mathrm{Re}G(j\omega)}{|G(j\omega)|^2}`
    ],
    example: [
      String.raw`G(s)=D+\frac1{s^2+3s+2},\quad\epsilon=0,\qquad D=\tfrac12:\ G(0)=1,\ \rho^*=2`,
      String.raw`D=0:\quad \frac{2\mathrm{Re}G(j\omega)}{|G(j\omega)|^2}=4-2\omega^2\to-\infty`
    ]
  },
  'Difference-system KYP': {
    equations: [
      String.raw`\Delta\dot x=A\Delta x+B\Delta u,\quad\Delta y=C\Delta x+D\Delta u,\quad W=\tfrac12\Delta x^{\mathsf T}P\Delta x`,
      String.raw`P\succ0,\quad Q(P,\epsilon,\rho)\succeq0,\quad 2(w(\Delta u,\Delta y)-\dot W)=\begin{bmatrix}\Delta x\\\Delta u\end{bmatrix}^{\mathsf T}Q\begin{bmatrix}\Delta x\\\Delta u\end{bmatrix}`
    ],
    example: [
      String.raw`A=\begin{bmatrix}0&1\\-2&-3\end{bmatrix},\ B=\binom01,\ C=\begin{bmatrix}1&0\end{bmatrix},\ \epsilon=0`,
      String.raw`D=\tfrac12:\quad P=\begin{bmatrix}3&1\\1&1\end{bmatrix},\ \rho=2;\qquad D=0:\quad \text{no finite feasible }\rho`
    ]
  },
  'Difference-system frequency test': {
    equations: [
      String.raw`\Delta x(0)=0:\quad\Delta Y(s)=G(s)\Delta U(s),\qquad G+G^*-\epsilon I-\rho G^*G\succeq0\quad\forall\omega`,
      String.raw`\Delta x(0)\ne0:\quad W=\tfrac12\Delta x^{\mathsf T}P\Delta x,\quad Q(P,\epsilon,\rho)\succeq0`
    ],
    example: [
      String.raw`G(s)=D+\frac1{s^2+3s+2},\quad\epsilon=0,\qquad D=\tfrac12:\ \rho^*=2`,
      String.raw`D=0:\quad \frac{2\mathrm{Re}G(j\omega)}{|G(j\omega)|^2}=4-2\omega^2\to-\infty`
    ]
  },
  'Direct storage or sector bounds': {
    equations: [
      String.raw`R(x,u)=u^{\mathsf T}y-\tfrac{\epsilon}{2}\|u\|^2-\tfrac{\rho}{2}\|y\|^2-\nabla V^{\mathsf T}f\geq0,\qquad V\geq0`,
      String.raw`V(x(T))-V(x(0))\leq\int_0^T w(u,y)\,dt,\qquad (\phi-\alpha z)^{\mathsf T}(\beta z-\phi)\geq0`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad V=\tfrac12(x_1^2+x_2^2),\quad\epsilon=0`,
      String.raw`w-\dot V=(x_1^2-1-\tfrac{\rho}{2})y^2:\quad \rho=-2\Rightarrow x_1^2y^2\geq0;\quad\rho=0,\ x=(0,1)\Rightarrow -1`
    ]
  },
  'Subsystem interconnection': {
    equations: [
      String.raw`\dot V_i\leq w_i,\qquad V=\sum_iV_i,\qquad \dot V\leq\sum_iw_i\leq u^{\mathsf T}y-\tfrac{\epsilon}{2}\|u\|^2-\tfrac{\rho}{2}\|y\|^2`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad V_1=\tfrac12x_1^2,\quad V_2=\tfrac12x_2^2`,
      String.raw`\dot V_1=x_1x_2,\quad\dot V_2=-x_1x_2+(1-x_1^2)y^2+uy,\quad\epsilon=0,\ \rho=-2:\quad w-\dot V=x_1^2y^2`
    ]
  },
  'Regional LMI or polynomial SOS': {
    equations: [
      String.raw`\Omega=\{x:g_i(x)\geq0\},\quad V-\sum_i s_i g_i\in\mathrm{SOS},\quad w-\nabla V^{\mathsf T}f-\sum_i t_i g_i\in\mathrm{SOS},\quad s_i,t_i\in\mathrm{SOS}`,
      String.raw`Q(\theta)=\sum_i\lambda_iQ(\theta_i),\quad\lambda_i\geq0,\quad\sum_i\lambda_i=1,\quad Q(\theta_i)\succeq0\ \forall i\ \Longrightarrow\ Q(\theta)\succeq0`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad V=\tfrac12(x_1^2+x_2^2),\quad\epsilon=0`,
      String.raw`\rho=-2:\quad w-\dot V=(x_1x_2)^2;\qquad \rho=-2.5:\quad w-\dot V=(x_1x_2)^2+(x_2/2)^2`
    ]
  },
  'Equilibrium linearization': {
    equations: [
      String.raw`f(\bar x,\bar u)=0,\quad\xi=x-\bar x,\quad v=u-\bar u,\quad z=y-\bar y`,
      String.raw`\dot\xi=A\xi+Bv,\quad z=C\xi+Dv,\quad A=f_x,\ B=f_u,\ C=h_x,\ D=h_u\quad\text{at }(\bar x,\bar u)`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad A=\begin{bmatrix}0&1\\-1&1\end{bmatrix},\ B=\binom01,\ C=\begin{bmatrix}0&1\end{bmatrix},\ D=0`,
      String.raw`P=I,\quad\epsilon=0:\qquad w-\dot V=(-1-\tfrac{\rho}{2})z^2,\quad \rho=-2\ \text{tight},\quad \rho=0\ \text{fails}`
    ]
  },
  'Classical Zubov PDE': {
    equations: [
      String.raw`\nabla Z\cdot f=-q(x)(1-Z),\quad Z(0)=0,\quad 0\leq Z<1,\quad q(x)>0\ \text{for }x\ne0`,
      String.raw`Z\to1\ \text{on the basin boundary}\quad\text{for the full basin characterization}`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1-(1-x_1^2)x_2,\quad P=\begin{bmatrix}3/2&1/2\\1/2&1\end{bmatrix},\quad S=\tfrac12x^{\mathsf T}Px`,
      String.raw`|x_1|\leq\tfrac12:\quad\dot S\leq-\tfrac3{16}\|x\|^2,\qquad S\leq\tfrac18\lambda_{\min}(P)\ \text{is invariant}`,
      String.raw`q=-\dot S,\quad Z=1-e^{-S}:\quad\nabla Z\cdot f=-q(1-Z)\quad\text{locally; not a passivity index}`
    ]
  },
  'Passivity storage PDE with PINN': {
    equations: [
      String.raw`V_\theta\geq0,\quad V_\theta(0)=0,\quad R_\theta=w(u,h(x,u))-\nabla V_\theta^{\mathsf T}f`,
      String.raw`L(\theta)=\mathrm{mean}_i\!\left[\max\{0,-R_\theta(x_i,u_i)\}^2\right]+\text{positivity penalties}`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad V_\theta=\tfrac{\theta}{2}(x_1^2+x_2^2),\quad\theta\geq0`,
      String.raw`\theta=1,\quad\epsilon=0,\quad\rho=-2:\qquad R_\theta=x_1^2x_2^2\geq0,\quad L_{\mathrm{residual}}=0`
    ]
  },
  'Incremental gradient descent': {
    equations: [
      String.raw`\Delta u=u^b-u^a,\quad\Delta y=y^b-y^a,\quad x^a(0)=x^b(0),\quad E=\int_0^T\|\Delta y\|^2dt>0,\quad r=\frac{\int_0^T\Delta u^{\mathsf T}\Delta y\,dt}{E},\quad\rho\leq2r\quad(\epsilon=0)`,
      String.raw`\delta\dot x=A_b\delta x+B_bv,\quad\delta y=C_b\delta x+D_bv,\quad\dot p=-A_b^{\mathsf T}p-C_b^{\mathsf T}w,\quad p(T)=0,\quad\mathcal T_b^*w=B_b^{\mathsf T}p+D_b^{\mathsf T}w`,
      String.raw`\Delta u=\sum_i c_i\varphi_i,\quad g_i=\frac1E\int_0^T\varphi_i^{\mathsf T}[\Delta y+\mathcal T_b^*(\Delta u-2r\Delta y)]\,dt,\quad g_\perp=g-\frac{c^{\mathsf T}g}{R^2}c`,
      String.raw`c_{\mathrm{new}}=R\frac{c-\alpha g_\perp}{\|c-\alpha g_\perp\|},\quad \frac{d\zeta}{ds}=-A_b(T-s)\zeta-B_b(T-s)v(T-s),\quad \zeta(0)=\delta x(T)`
    ],
    example: [
      String.raw`\dot x=x-x^3+u,\quad y=x,\quad x^a(0)=x^b(0)=-1,\quad u^a=0.8\sin(1.2t),\quad T=4`,
      String.raw`u^b=u^a+\sum_{i=0}^3 c_i\cos(i\pi t/4),\quad \|c\|=R=0.8,\quad c_{\mathrm{initial}}=(0.8,0,0,0),\quad\epsilon=0`,
      String.raw`2r_{\mathrm{initial}}\approx0.93644,\quad 2r_{\mathrm{after\ 80\ steps}}\approx-1.28192`
    ]
  },
  'Two-trajectory storage': {
    equations: [
      String.raw`\Delta u=u^a-u^b,\quad\Delta y=y^a-y^b,\quad W(x^a,x^b)\geq0,\quad W(x,x)=0`,
      String.raw`\partial_aW\,f(x^a,u^a)+\partial_bW\,f(x^b,u^b)\leq\Delta u^{\mathsf T}\Delta y-\tfrac{\epsilon}{2}\|\Delta u\|^2-\tfrac{\rho}{2}\|\Delta y\|^2`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad W=\tfrac12\|x^a-x^b\|^2`,
      String.raw`x^a=(2,1),\ x^b=(1,2),\ \Delta u=0,\ \epsilon=0,\ \rho=-2:\quad \Delta y=-1,\quad\dot W=3,\quad w-\dot W=1-3=-2`
    ]
  },
  'Jacobian and differential metric': {
    equations: [
      String.raw`\delta\dot x=A\delta x+B\delta u,\quad\delta y=C\delta x+D\delta u,\quad V_\delta=\tfrac12\delta x^{\mathsf T}M(x)\delta x`,
      String.raw`\dot V_\delta=\tfrac12\delta x^{\mathsf T}(MA+A^{\mathsf T}M+\dot M)\delta x+\delta x^{\mathsf T}MB\delta u,\quad \dot M=\sum_i\frac{\partial M}{\partial x_i}f_i,\quad w(\delta u,\delta y)-\dot V_\delta\geq0`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad J=\begin{bmatrix}0&1\\-1-2x_1x_2&1-x_1^2\end{bmatrix}`,
      String.raw`x=(1,1),\ M=I,\ \delta x=(1,-1),\ \delta u=0,\ \epsilon=0,\ \rho=-2:\quad\dot V_\delta=2,\quad w=1,\quad w-\dot V_\delta=-1`
    ]
  },
  'Incremental Zubov PDE': {
    equations: [
      String.raw`F=(f(x^a,u),f(x^b,u)),\quad Z(x,x)=0,\quad\nabla Z\cdot F=-q(x^a,x^b)(1-Z),\quad q>0\ \text{off the diagonal}`,
      String.raw`\dot W\leq w(\Delta u,\Delta y)\quad\text{must be checked separately}`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1-(1-x_1^2)x_2,\quad \|x^a\|,\|x^b\|\leq\tfrac14,\quad \delta=x^a-x^b`,
      String.raw`W=\tfrac12\delta^{\mathsf T}\begin{bmatrix}3/2&1/2\\1/2&1\end{bmatrix}\delta,\quad\dot W\leq-0.34\|\delta\|^2,\quad Z=1-e^{-W},\quad q=-\dot W`,
      String.raw`\nabla Z\cdot F=-q(1-Z)\quad\text{on an invariant paired subset; no incremental index is implied}`
    ]
  },
  'Lifted passivity PDE with PINN': {
    equations: [
      String.raw`W_\theta(x^a,x^b)\geq0,\quad W_\theta(x,x)=0,\quad L(\theta)=\mathrm{mean}_i\!\left[\max\{0,\dot W_\theta-w(\Delta u,\Delta y)\}^2\right]_i`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad W_\theta=\tfrac{\theta}{2}\|x^a-x^b\|^2`,
      String.raw`x^a=(2,1),\ x^b=(1,2),\ \Delta u=0,\ \theta=1,\ \epsilon=0,\ \rho=-2:\quad \dot W_\theta=3,\quad w=1,\quad L_{\mathrm{sample}}=4`
    ]
  },
  'Integral supply test': {
    equations: [
      String.raw`\mathcal W=\int_0^T u^{\mathsf T}y\,dt,\quad E_u=\int_0^T\|u\|^2dt,\quad E_y=\int_0^T\|y\|^2dt`,
      String.raw`V(x(0))=0\ \text{or}\ V(x(T))=V(x(0)):\quad\epsilon E_u+\rho E_y\leq2\mathcal W,\qquad E_y>0,\ \epsilon=0:\ \rho\leq\frac{2\mathcal W}{E_y}`
    ],
    example: [
      String.raw`G(s)=D+\frac1{s^2+3s+2},\quad u=\cos(\omega t)\ \text{in periodic steady state},\quad\epsilon=0`,
      String.raw`D=\tfrac12,\ \omega=1:\quad G(j) = 0.6-0.3j,\ \rho\leq\tfrac83;\qquad D=0,\ \omega=2:\quad G(2j)=-0.05-0.15j,\ \rho\leq-4`
    ]
  },
  'Stochastic input sampling': {
    equations: [
      String.raw`b_k=\frac{2\mathcal W_k-\epsilon E_{u,k}}{E_{y,k}},\quad E_{y,k}>0,\qquad \rho\leq\min_k b_k`,
      String.raw`\mathcal W_k=\int u_k^{\mathsf T}y_k\,dt,\quad E_{u,k}=\int\|u_k\|^2dt,\quad E_{y,k}=\int\|y_k\|^2dt\quad\text{(reset or state-cycle trials)}`
    ],
    example: [
      String.raw`G(s)=D+\frac1{s^2+3s+2},\quad u=\cos(\omega t)\ \text{in periodic steady state},\quad\epsilon=0`,
      String.raw`D=\tfrac12,\ \omega=1:\ b=\tfrac83;\qquad D=0,\ \omega=2:\ b=-4\qquad\text{(deterministic illustrative trials)}`
    ]
  },
  'Gradient descent on inputs': {
    equations: [
      String.raw`\min_\theta b(\theta),\qquad b(\theta)=\frac{2\mathcal W-\epsilon E_u}{E_y},\quad E_y>0,\quad u=u(t;\theta)`,
      String.raw`\text{Alternatively, at fixed }\rho:\quad\min_\theta\frac{2\mathcal W-\rho E_y}{E_u},\quad E_u>0`
    ],
    example: [
      String.raw`G(s)=\frac1{s^2+3s+2},\quad\epsilon=0,\quad u=\cos(\omega t)\ \text{in periodic steady state}`,
      String.raw`b(\omega)=4-2\omega^2,\quad b(1)=2,\quad b(2)=-4,\quad b(\omega)\to-\infty\ \text{as }\omega\to\infty`
    ]
  },
  'Paired input-output experiments': {
    equations: [
      String.raw`\mathcal W_\Delta=\int\Delta u^{\mathsf T}\Delta y\,dt,\quad E_{u\Delta}=\int\|\Delta u\|^2dt,\quad E_{y\Delta}=\int\|\Delta y\|^2dt`,
      String.raw`\text{zero initial paired storage or closed paired state cycle}:\quad\epsilon E_{u\Delta}+\rho E_{y\Delta}\leq2\mathcal W_\Delta`
    ],
    example: [
      String.raw`G(s)=D+\frac1{s^2+3s+2},\quad u^a=\cos(\omega t)\ \text{in periodic steady state},\quad u^b=y^b=0,\quad\epsilon=0`,
      String.raw`D=\tfrac12,\ \omega=1:\quad\rho\leq\tfrac83;\qquad D=0,\ \omega=2:\quad\rho\leq-4\qquad\text{(trial bounds)}`
    ]
  },
  'Small perturbation experiments': {
    equations: [
      String.raw`\delta y_h=\frac{y_h-y}{h},\quad\Delta u=hv,\quad\Delta y=h\delta y_h,\qquad\epsilon\int\|\Delta u\|^2dt+\rho\int\|\Delta y\|^2dt\leq2\int\Delta u^{\mathsf T}\Delta y\,dt`
    ],
    example: [
      String.raw`G(s)=\tfrac12+\frac1{s^2+3s+2},\quad v=\cos t\ \text{in periodic steady state},\quad\epsilon=0`,
      String.raw`\delta y_h\ \text{is independent of }h,\qquad \rho\leq\tfrac83\ \text{for this trial},\quad \rho^*=2`
    ]
  },
  'Fit storage from segments': {
    equations: [
      String.raw`V_P(x)=\tfrac12x^{\mathsf T}Px,\quad P\succeq0,\qquad \tfrac12\mathrm{tr}\!\left[P(x_bx_b^{\mathsf T}-x_ax_a^{\mathsf T})\right]\leq\int_{t_a}^{t_b}w(u,y)\,dt`
    ],
    example: [
      String.raw`A=\begin{bmatrix}0&1\\-2&-3\end{bmatrix},\quad B=\binom01,\quad C=\begin{bmatrix}1&0\end{bmatrix},\quad D=\tfrac12`,
      String.raw`P=\begin{bmatrix}3&1\\1&1\end{bmatrix},\quad\epsilon=0,\quad\rho=2:\qquad Q(P,0,2)\succeq0\quad\Longrightarrow\quad\Delta V_P\leq\int w\,dt`
    ]
  },
  'Identify a model and error set': {
    equations: [
      String.raw`\dot x\approx Ax+Bu,\quad y\approx Cx+Du,\qquad Q(P,\epsilon,\rho;A,B,C,D)\succeq0\quad\forall(A,B,C,D)\in\mathcal U`,
      String.raw`Q(\theta)=\sum_i\lambda_iQ(\theta_i),\quad\lambda_i\geq0,\quad\sum_i\lambda_i=1:\qquad Q(\theta_i)\succeq0\ \forall i\quad\text{with common }P`
    ],
    example: [
      String.raw`\mathcal U=\left\{\left(\begin{bmatrix}0&1\\-2&-3\end{bmatrix},\binom01,\begin{bmatrix}1&0\end{bmatrix},\tfrac12\right)\right\},\qquad P=\begin{bmatrix}3&1\\1&1\end{bmatrix}`,
      String.raw`\epsilon=0,\quad\rho=2:\quad Q(P,0,2)\succeq0\qquad\text{(known-model singleton, not an identified error set)}`
    ]
  },
  'Fit storage on state pairs': {
    equations: [
      String.raw`W_P(x^a,x^b)=\tfrac12(x^a-x^b)^{\mathsf T}P(x^a-x^b),\quad P\succeq0,\quad W_P(x,x)=0`,
      String.raw`W_P(t_b)-W_P(t_a)\leq\int_{t_a}^{t_b}w(\Delta u,\Delta y)\,dt`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2`,
      String.raw`P=I,\ x^a=(2,1),\ x^b=(1,2),\ \Delta u=0,\ \epsilon=0,\ \rho=-2:\quad\dot W_P=3>w(\Delta u,\Delta y)=1`
    ]
  },
  'Estimate local Jacobians': {
    equations: [
      String.raw`\Delta\dot x\approx A\Delta x+B\Delta u,\quad\Delta y\approx C\Delta x+D\Delta u,\qquad A=f_x,\ B=f_u,\ C=h_x,\ D=h_u\quad\text{at }(\bar x,\bar u)`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad(\bar x,\bar u)=(0,0)`,
      String.raw`A=\begin{bmatrix}0&1\\-1&1\end{bmatrix},\quad B=\binom01,\quad C=\begin{bmatrix}0&1\end{bmatrix},\quad D=0,\quad P=I,\quad\epsilon=0,\quad\rho=-2\ \text{tight}`
    ]
  },
  'Bound Jacobian uncertainty': {
    equations: [
      String.raw`(A,B,C,D)\in\mathcal U,\qquad w(\delta u,\delta y)-\dot V_\delta\geq0\quad\forall(A,B,C,D)\in\mathcal U`,
      String.raw`V_\delta=\tfrac12\delta x^{\mathsf T}M(x)\delta x,\quad\dot V_\delta=\tfrac12\delta x^{\mathsf T}(MA+A^{\mathsf T}M+\dot M)\delta x+\delta x^{\mathsf T}MB\delta u`
    ],
    example: [
      String.raw`\dot x_1=x_2,\quad\dot x_2=-x_1+(1-x_1^2)x_2+u,\quad y=x_2,\quad x=(1,1):\quad J=\begin{bmatrix}0&1\\-3&0\end{bmatrix}`,
      String.raw`M=I,\quad\delta x=(1,-1),\quad\delta u=0,\quad\epsilon=0,\quad\rho=-2:\quad\dot V_\delta=2>w=1`
    ]
  }
};
