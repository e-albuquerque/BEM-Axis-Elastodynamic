// ============================================================================
// barra.geo - Malha Axissimetrica no Plano Meridiano (r, z) para o AXIDIN
// Dissertacao de Mestrado: Ronaldo Carrion (UNICAMP, 2000) - Capitulo 4
// Cilindro macico: r in [0.0, 0.6] m, z in [0.0, 12.0] m (64 elementos ctes)
// ============================================================================

R = 0.6;
L = 12.0;

// Pontos do contorno gerador no plano meridiano (r, z)
// (O eixo de simetria r = 0 nao e discretizado por elementos de contorno)
Point(1) = {0.0, 0.0,  0.0, 0.1};
Point(2) = {R,   0.0,  0.0, 0.05};
Point(3) = {R,   0.50, 0.0, 0.25};
Point(4) = {R,   0.75, 0.0, 0.25};
Point(5) = {R,   L,    0.0, 0.05};
Point(6) = {0.0, L,    0.0, 0.1};

// Segmentos do contorno ativo (orientacao anti-horaria)
Line(1) = {1, 2}; // Base inferior (z = 0)
Line(2) = {2, 3}; // Lateral livre inferior (r = R, 0 <= z <= 0.50)
Line(3) = {3, 4}; // Anel lateral carregado (r = R, 0.50 <= z <= 0.75)
Line(4) = {4, 5}; // Lateral livre superior (r = R, 0.75 <= z <= 12.0)
Line(5) = {5, 6}; // Topo superior (z = L)
Line(6) = {6, 1}; // Eixo de simetria (r = 0, apenas fechamento geometrico)

// Discretizacao exata de 64 elementos de contorno ativos:
// 7 na base + (3 + 1 + 46) na lateral + 7 no topo = 64 elementos
Transfinite Curve {1, 5} = 8;
Transfinite Curve {2}    = 4;
Transfinite Curve {3}    = 2;
Transfinite Curve {4}    = 47;
Transfinite Curve {6}    = 51;

Curve Loop(1) = {1, 2, 3, 4, 5, 6};
Plane Surface(1) = {1};

// Grupos Fisicos (Physical Groups) lidos pelo Meshio em preproc.py
Physical Curve("bottom",       1) = {1};
Physical Curve("outer_free",   2) = {2, 4};
Physical Curve("outer_loaded", 3) = {3};
Physical Curve("top",          4) = {5};
Physical Surface("surf1",      5) = {1};
