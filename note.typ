#set document(title:"交替离子链的临界密度与周期长度",author:"Codex (OpenAI AI model)")
#set page(paper:"a4",margin:(x:22mm,top:23mm,bottom:22mm))
#let teal=rgb("#006c69")
#let ink=rgb("#152c42")
#let rust=rgb("#a34424")
#set text(font:("Libertinus Serif","Noto Serif SC","SimSun"),size:11.45pt,lang:"zh",fill:ink)
#set par(leading:.79em,justify:true)
#show math.equation.where(block:true): set block(above:.76em,below:.76em)
#let sans(body)=text(font:("Arial","Microsoft YaHei"),body)
#let head(body)=block(above:1.12em,below:.6em)[#text(size:14pt,weight:"bold",fill:teal)[#sans(body)]]
#let title(body)=block(above:0pt,below:.95em)[#text(size:21pt,weight:"bold")[#sans(body)]]
#let boxnote(body)=block(width:100%,fill:rgb("#ecf6f4"),inset:(x:12pt,y:10pt),stroke:(left:2pt+teal),above:.8em,below:.8em,body)
#let tag(body)=text(fill:rust,weight:"bold")[#sans(body)]
#title[交替离子链的临界密度与周期长度]
#block(above:4pt,below:10pt)[#text(fill:teal,size:11pt)[#sans[第一作者　*Codex*（OpenAI 人工智能模型）　·　研究草稿，未经同行评审]]]

在 Bétermin、Knüpfer 和 Nolte 的交替链模型中，同种粒子间的势为 $r^(-p)+r^(-q)$，异种为 $r^(-p)-r^(-q)$，其中 $p>q>1$。文献 [1] 定理 2.8 给出了高密度结晶结论。其低密度部分若理解为对每个偶周期都成立，便会遇到下述反例。
#boxnote[
  #tag[主要结论]　取 $(p,q)=(12,6)$ 和 $0.28 <= rho^6 <= 0.29$。等距链在二粒子周期中唯一最优，但四粒子周期中有更优的链。若允许任选偶周期，则对全部 $q>=4, p>=2q$，等距链最优当且仅当
  $ rho^(p-q) >= (q eta(q))/(p zeta(p)), quad eta(q)=(1-2^(1-q))zeta(q). $
  任何固定偶周期的临界值都严格低于此值，两者之差为 $Theta(N^(-1/2))$。
]
#head[1　归一化与固定周期]
令 $N$ 为偶数，$rho$ 为粒子数密度。固定原点，以平均间距为单位写出正间距 $d_i=rho(x_(i+1)-x_i)$，按周期延拓，$⟨ d ⟩=1$。尖括号表示对周期内所有起点平均。设
$ t=rho^(p-q), quad b_(i,k)=1/k sum_(j=0)^(k-1) d_(i+j), quad M_(r,k)=⟨ b_(i,k)^(-r) ⟩. $
按 [1] 定义 2.1，每对计两个方向。将每粒子能量除以 $2rho^q$ 得到
$ F_t(d)=sum_(k>=1) (t k^(-p) M_(p,k)+(-1)^k k^(-q) M_(q,k)). $
每个固定构型的最小间距为正，故级数绝对收敛。记 $bold(1)$ 为全等间距，并定义
$ D_t=F_t(d)-F_t(bold(1))=t A-B, quad A=sum_(k>=1) k^(-p)(M_(p,k)-1), $
$ B=sum_(k>=1) (-1)^(k+1) k^(-q)(M_(q,k)-1), quad T_N=sup_(d != bold(1), ⟨ d ⟩=1) B/A. $
严格凸性给出非等距时 $A>0$。因此 $t>T_N$ 时等距唯一最优，$t<T_N$ 时存在更优者，$t=T_N$ 时等距仍最优。二周期微扰给出 $T_N>0$，见下一页。

#tag[统一高密度界]　由两次 Jensen 不等式，$1<=M_(r,k)<=M_(r,1)$。保留 $B$ 中的正项，并用 $u^(q/p)-1<=(q/p)(u-1)$，可得
$ B <= (1-2^(-q))zeta(q)(M_(q,1)-1) <= q/p (1-2^(-q))zeta(q) A. $
故对所有 $p>q>1$，高密度一侧确实存在与周期无关的充分条件。

#head[量词为何重要]
若比较集合为所有偶周期构型的并集，临界值为 $sup_N T_N$。低于它时，只需找到一个允许降低能量的周期。若要求每个固定周期在同一临界值以上等距最优、以下都能降低能量，则必须所有 $T_N$ 相同。[1] 式 (3.3) 的上确界取在给定周期的构型类中，单独证明它一致有界并不能推出它与周期无关。
#pagebreak()
#set text(size:11pt)
#title[两个周期给出不同的答案]
#head[2　二粒子周期的精确阈值]
写 $d=(1-u,1+u)$，$0<abs(u)<1$。跨越偶数个间距的距离保持不变，跨越奇数个间距的距离轮流取 $k-u$ 和 $k+u$。令 $Z(s)=sum_(k>=1, k " 奇") k^(-s)=(1-2^(-s))zeta(s)$。对称二项式展开给出
$ C_r(u)=sum_(j>=1) ((r)_(2j))/((2j)!) Z(r+2j)u^(2j), quad A=C_p(u), quad B=C_q(u), $
其中 $(r)_m=r(r+1) dots.c (r+m-1)$。对称化后各项非负，求和可以交换。记第 $j$ 项的分子、分母系数之比为 $R_j$。因 $Z$ 由正指数函数相加而成，Hölder 不等式给出 $log Z$ 凸，故 $Z(s+2)/Z(s)$ 随 $s$ 非减。于是
$ R_(j+1)/R_j = ((q+2j)(q+2j+1))/((p+2j)(p+2j+1)) dot (Z(q+2j+2)/Z(q+2j))/(Z(p+2j+2)/Z(p+2j)) < 1. $
因此 $B/A$ 是这些比值的加权平均，严格小于 $R_1$，且 $u -> 0$ 时趋于 $R_1$。由此
$ T_2=(q(q+1)Z(q+2))/(p(p+1)Z(p+2)). $
二周期构型可在任意偶周期中重复，故 $T_N>=T_2>0$。特别地，取 $p=12,q=6$，用 $Z(14)>=1$ 和 $Z(8)<=1+3^(-8)+3^(-7)/7$ 即得 $T_2<0.27$。
#tag[适用范围]　固定 $q$ 令 $p$ 从上方趋于 $q$。此时 $T_2 -> 1$，而 $q eta(q)/(p zeta(p)) -> 1-2^(1-q)<1$。因此首页的全周期公式不能推广到任意接近的指数。
#head[3　一个只需四项的严格反例]
仍取 $(12,6)$。选用 $d=(19,19,19,23)/20$，其均值为 1。记 $a$ 为 $k$ 除以 4 的余数。长度为 $k$ 的四个窗口中，恰有 $a$ 个包含额外一次长间距。因此
$ W_r(k)=k^(-r)(M_(r,k)-1)=(4-a)/4 (k-a/20)^(-r)+a/4 (k+(4-a)/20)^(-r)-k^(-r). $
取 $t=29/100$。以有理数直接代入 $k=1,2,3,4$，得到
$ sum_(k=1)^4 (t W_12(k)+(-1)^k W_6(k)) < -0.00148. $
由 $0<=W_r(k)<=(20/19)^r k^(-r)$ 和积分判别法，剩余项的绝对值至多为
$ t (20/19)^12/(11 dot 4^11) + (20/19)^6/(5 dot 4^5) < 0.00027. $
#boxnote[所以 $D_(0.29)<-0.00121$。因 $A>0$，整个 $[0.28,0.29]$ 上均有 $D_t<0$。这给出了 $T_2<0.27<0.29<T_4$，无需假设四粒子试探构型本身已经最优。]
#head[与猜想 2.7 的区别]
文献 [2] 用 $f(r)=exp(-r^2/4)$，同种取 $-f$，异种取 $+f$。周期长度固定为 4，将位置 $(0,1,2,3)$ 变为 $(0,1.5,2,2.5)$，原始每粒子能量降低约 $0.07488141933554$。附带脚本以有理数分别包围指数函数与周期尾和。上文第 3 节则使用 [1] 式 (2.4) 的两种反幂势，直接比较不同周期的最优性。

#pagebreak()
#set text(size:11.25pt)
#title[任意周期下的最优性]
#head[4　控制取平均带来的误差]
以下设 $q>=4, p>=2q$，记 $s=p/q>=2$，$c=eta(q)/zeta(p)$，$T=c/s$。本页允许 $d$ 取任意正的周期向量，暂不要求均值为 1。令 $y_i=d_i^(-q)$，并定义
$ H(y)=(y^s-1)/s -(y-1), quad V=⟨H(y_i)⟩. $
由凸函数 $a mapsto y^a$ 从 0 出发的割线斜率随 $a$ 递增，
$ H(y)>=(y^2-1)/2-(y-1)=1/2 (y-1)^2>=1/2 (sqrt(y)-1)^2. $
故 $V$ 非负，仅在 $d=bold(1)$ 时为零。这里用到了 $s>=2$，因为所比较的是 2 和 $s$ 两处的割线斜率。

#tag[引理]　记 $J_(r,k)=M_(r,1)-M_(r,k)>=0$，则
$ J_(q,k)<=4k V, quad J_(p,k)<=s(V+J_(q,k)). $
证明第一式时，在任意连续 $k$ 个间距上用横线表示平均。由幂平均不等式，$(overline(d))^(-q)$ 为 $y$ 的 $-1/q$ 阶平均，至少是调和平均。令 $S=sum_i 1/y_i$，此处的和仅遍历窗口内的 $k$ 个位置。于是
$ overline(y) - (overline(d))^(-q)
  <= overline(y)-k/S
  = 1/(k S) sum_(i<j) (y_i-y_j)^2/(y_i y_j)
  <= 2/k sum_(i<j) (sqrt(y_i)-sqrt(y_j))^2. $
最后一步用到 $S y_i y_j>=y_i+y_j$。由方差恒等式，最右端为 $2sum_i (sqrt(y_i)-overline(sqrt(y)))^2$，至多为 $4sum_i H(y_i)$。对窗口起点取平均即得第一式。第二式直接来自 $y^s=1+s(y-1)+s H(y)$，在窗口平均间距处舍去非负的 $H$ 项即可。
#head[5　临界点上的统一下界]
将 $M_(r,k)=M_(r,1)-J_(r,k)$ 代入能量。由于 $T zeta(p)=eta(q)/s$，一次项恰好抵消，而奇数 $k$ 的 $J_(q,k)$ 项具有正号。利用 $J_(r,1)=0$ 得
$ D_T >= eta(q)V-T sum_(k>=2) k^(-p) J_(p,k) - sum_(k " 偶") k^(-q) J_(q,k). $
代入引理并合并同类项，得到
$ D_T >= [c (1-4(zeta(p-1)-1))-2^(3-q) zeta(q-1)]V. $
由积分比较，$zeta(3)<5/4$，$zeta(7)-1<1/128+integral_2^infinity x^(-7) dif x=1/96$。因 $p>=8$ 且 $c>1-2^(1-q)>=7/8$，括号内至少为 $(7/8)(1-4/96)-5/8=41/192>1/8$。于是
#boxnote[对任意正周期向量均有 $D_T>=V/8$。恢复均值 1 时，因 $A>=0$，同一结论对 $t>=T$ 成立。等距链在这整个范围内是唯一最优解。]
#head[间距偏差的定量估计]
将上一不等式乘以 $N$，若 $N D_T<=L$，则
$ sum_(i=1)^N (d_i^(-q/2)-1)^2<=16L. $
给定 $0<epsilon<1$，每个满足 $abs(d_i-1)>=epsilon$ 的间距至少贡献 $(1-(1+epsilon)^(-q/2))^2$，这由 $x^(-q/2)$ 的凸性与单调性可知。因此在该能量范围内，明显偏离单位长度的间距数有与 $N$ 无关的上界。
#pagebreak()
#title[有限周期的误差有多大]
#head[6　临界值的双边估计]
恢复 $⟨d⟩=1$，以下均对非等距链讨论。由定义
$ T-T_N=inf_d D_T/A. $
#tag[下界]　令 $b=⟨y⟩-1>=0$，则 $A<=zeta(p)s(V+b)$。若所有 $y_i>=1/2$，对整个周期使用上一页的调和平均比较，可得
$ b<=⟨y⟩-1/⟨1/y⟩<=⟨y+1/y-2⟩<=4V. $
第二步用 $1/u>=2-u$，最后一步用 $(y-1)^2/y<=4H(y)$。若某个 $y_i<1/2$，则 $V>1/(8N)$，同时
$ b<=sqrt(⟨(y-1)^2⟩)<=sqrt(2V). $
故总有 $A<=C sqrt(N)V$。第 5 节给出 $T-T_N>=c_1/sqrt(N)$。下文估计中的正常数只依赖 $p,q$。

#tag[上界]　取 $a=1-1/sqrt(N)$，让 $N-1$ 个间距等于 $a$，剩下一个为 $N-(N-1)a$。对任何 $k$，包含长间距的窗口比例至多为 $min(1,k/N)$。所以对 $r=p,q$，
$ 0<=a^(-r)-M_(r,k)<=a^(-r) min(1,k/N). $
由 $sum_(k>=1) k^(1-r)<infinity$，此链的 $F_T$ 与常间距 $a$ 的能量相差 $O(1/N)$。函数 $g(a)=T zeta(p) a^(-p)-eta(q)a^(-q)$ 满足 $g'(1)=0$，故 $D_T=O(1/N)$。又有 $A>=M_(p,1)-1>=(1-1/N)a^(-p)-1=p/sqrt(N)+O(1/N)$。取比值并调整有限多个小 $N$ 的常数即得
$ 0<c_1/sqrt(N)<= T-T_N <= c_2/sqrt(N). $
#head[7　所有偶周期上的能量下确界]
令 $rho_(ast) = T^(1/(p-q))$，$u=min(rho,rho_(ast))$。令 $cal(A)_N^rho$ 表示第 1 节所述密度和周期下的构型集。按原文双向计数，
$ inf_(N " 偶", X in cal(A)_N^rho) E(X) = 2(zeta(p) u^p - eta(q) u^q). $
高密度部分由第 5 节证明。若 $rho<rho_(ast)$，把实际间距乘以 $rho_(ast)$，第 5 节无均值限制的下界乘以 $2rho_(ast)^q$ 即给出所求下界，且有限周期不能取等。令 $N-1$ 个实际间距为 $1/rho_(ast)$，剩余间距补足 $N/rho$，上面的窗口估计表明能量趋于下界。故低密度时，充分大的偶周期中等距链都不再最优。

#tag[低密度时的大间距]　固定 $rho<rho_(ast)$。若能量与下确界之差为 $O(1/N)$，令 $d_i=rho_(ast)(x_(i+1)-x_i)$，取 $0<epsilon<min(1,rho_(ast)/rho-1)$。由上一页估计，超过 $1+epsilon$ 的间距只有 $O(1)$ 个。它们的总长至少为 $N(rho_(ast)/rho-1-epsilon)$，故其中至少一个间距与 $N$ 同阶。
#v(5pt)
#line(length:100%,stroke:.45pt+rgb("#a4bfbd"))
#set text(size:9.2pt)
[1] L. Bétermin, H. Knüpfer, F. Nolte. #link("https://doi.org/10.1007/s10955-020-02603-2")[#text(fill:teal)[Note on Crystallization for Alternating Particle Chains]]. _J. Stat. Phys._ 181, 803–815 (2020). 定义 2.1、定理 2.8、式 (3.3)。

[2] #link("https://github.com/xiujiang4/alternating-particle-chains")[#text(fill:teal)[xiujiang4/alternating-particle-chains]]，高斯势反例手稿。该反例针对猜想 2.7，与本文势函数不同。本文为独立推导，未经过同行评审，尚未确认优先权。
