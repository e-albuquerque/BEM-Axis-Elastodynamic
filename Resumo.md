# Resumo

CARRION, Ronaldo, Síntese de Concentrador Acústico através de uma Formulação Axi-simétrica do Método dos Elementos de Contorno, Campinas, Faculdade de Engenharia Elétrica e de Computação, Universidade Estadual de Campinas, 2000, 143 p. Dissertação de Mestrado

Este trabalho apresenta uma formulação por Elementos de Contorno para a análise da resposta dinâmica de corpos elásticos axi-simétricos que simulam o comportamento de concentradores acústicos. Esta formulação requer a integração de algumas funções, charnadas de soluções fundamentais ou núcleos. Por se tratar de um problema com simetria axial, as soluções fundamentais 3D foram transformadas em soluções fundamentais axi-simétricas através da mudança de coordenadas retangulares para cilíndricas e posterior integração sobre o eixo azimutal, o que diminui o problema de uma dimensão. A integração numérica de alguns núcleos dinâmicos apresenta singularidade e isto é contornado através da subtração dos correspondentes núcleos estáticos, artifício este, chamado de regularização da integral singular. A implementação por Elementos de Contorno é validada pela determinação da resposta de um cilíndro cujos dados modais são conhecidos, isto é, as freqüências naturais e os modos de vibração. A metodologia é também aplicada para analisar a resposta de um concentrador acústico empregado em terapia médica.

**Palavras Chave**

Método dos Elementos de Contorno, Corpos Axi-simétricos, Concentradores Acústicos


**Equação integral**

\begin{aligned}
& \frac{1}{2} \bar{u}_j(\xi, \omega)=\int_{\Gamma} \int_0^{2 \pi}\left[\vec{u}_{i j(3 D, D I N)}^*-\vec{u}_{i j(3 D, E S T)}^*\right] \bar{t}_j \mathrm{~d} \theta \mathrm{~d} \Gamma(x)+ \\
& +\int_{\Gamma} \vec{u}_{i j(A X I, . E S T)}^* \bar{t}_j \mathrm{~d} \Gamma(x)+ \\
& -\int_{\Gamma} \int_0^{2 \pi}\left[\bar{t}_{i j(3 D, D I N)}^*-\bar{t}_{i j(3 D, E S T)}^*\right] \bar{u}_j \mathrm{~d} \theta \mathrm{~d} \Gamma(x)+ \\
& +\int_{\Gamma} \bar{t}_{i j(A X I, . E S T)}^* \bar{u}_j \mathrm{~d} \Gamma(x)
\end{aligned}

\begin{array}{ll}
3 D & =\text { problema tridimensional (coordenadas cartesianas); } \\
A X I & =\text { problema axi-simétrico (coordenadas cilíndricas); } \\
E S T & =\text { problema estático; } \\
D I N & =\text { problema dinâmico. }
\end{array}

As integrais das diferenças dos núcleos dinâmico e estático (primeira e terceira da Equação (4.9)) não apresentam singularidade quando executadas da maneira expressa acima porque elas são da mesma ordem nos dois problemas ( $1 / r$ para o deslocamento e $1 / r^2$ para a força de superfície). Isto é chamado de regularização da integral singular [Kane 1994], e com isto tais integrais podem ser resolvidas pela fórmula padrão de Quadratura Gaussiana. Já as integrais

dos núcleos estáticos axi-simétricos (segunda e quarta da Equação (4.9)) foram anteriormente resolvidas no Capítulo 3. Com isto, é possível fazer as quatro integrais de (4.9).

Uma vez encontrada uma maneira de realizar as integrações dos núcleos tridimensionais axi-simétricos, vamos passar aos exemplos para validar o programa.

# 4.2 - EXEMPLOS ELASTODINÂMICOS AXI-SIMÉTRICOS

Devido à inexistência de um programa computacional elastodinâmico axi-simétrico na literatura pesquisada, os exemplos envolvidos neste item têm como base de comparação apenas as soluções analíticas. A validação do programa montado para este trabalho, que será citado a partir deste ponto como AXIDIN (axi-simétrico dinâmico), se dará a partir do cálculo das freqüências naturais e dos modos de vibração das estruturas exemplificadas. Também serão feitas algumas animações destes modos.

## 4.2.1 - BARRA FIXA-LIVRE

Este exemplo difere daquele feito no item 3.2.1 apenas no carregamento que agora é periódico e harmônico. Desta maneira temos uma barra fixa-livre com área da seção transversal circular, cuja aproximação é feita através de um cilindro no qual a relação entre altura e diâmetro é 10:1, com um carregamento axial de tração periódico uniformemente distribuído na extremidade livre, como mostra a Figura 4.1

Abaixo segue a fórmula para o cálculo analítico das frequências naturais $\left(\omega_n\right)$ que será feito com precisão de $1 / 100$ [Richart Jr/ Hall Jr/ Woods 1970]:

$ \omega_n=\frac{n \pi v_c}{2 L} \quad \text { com } n=1,3,5, \ldots $

$\operatorname{Com} v_c{ }^2=\frac{E}{\rho}$
onde:

$E=$ módulo de elasticidade linear do material

$\rho=$ densidade de massa do material

$L=$ comprimento da barra

Para este exemplo:

$$
\begin{array}{ll}
E=2,6 & {\left[\mathrm{~N} / \mathrm{m}^2\right]} \\
\rho=1,0 & {\left[\mathrm{~kg} / \mathrm{m}^3\right]} \\
L=12,0 & {[\mathrm{~m}]}
\end{array}
$$


Assim, aplicando a Equação (4.10), temos:

$$
\begin{array}{ll}
\omega_1=0,21 & {[\mathrm{rad} / \mathrm{s}]} \\
\omega_3=0.63 & {[\mathrm{rad} / \mathrm{s}]} \\
\omega_5=1,06 & {[\mathrm{rad} / \mathrm{s}]}
\end{array}
$$