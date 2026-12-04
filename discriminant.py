import sympy as sp

# Définition de la variable et du polynôme
x = sp.symbols('x')
f = 2*x**3 + 2*x**2 - 74*x + 70

# Calcul direct du discriminant avec SymPy
delta_direct = sp.discriminant(f, x)
print(f"Discriminant algébrique (direct) : {delta_direct}")

# Calcul et extraction des racines (depuis les clés du dictionnaire retourné par sp.roots)
racines = sp.roots(f, x)
x_vals = list(racines.keys())
print(f"Valeurs des racines : {x_vals}")

# Construction de la matrice de Vandermonde
V = sp.Matrix([
    [1, x_vals[0], x_vals[0]**2],
    [1, x_vals[1], x_vals[1]**2],
    [1, x_vals[2], x_vals[2]**2]
])
print(f"Matrice de Vandermonde :\n{V}")

# Calcul du déterminant
det_V = V.det()
print(f"Déterminant de V : {det_V}")

a_3 = 2 # Le coefficient dominant de f(x)

# Formule du discriminant via Vandermonde : Δ = a_3^(2n-2) * det(V)^2
# Pour n=3, 2n-2 = 4
delta_vandermonde = a_3**4 * det_V**2
print(f"Discriminant (via Vandermonde) : {delta_vandermonde}")

print(f"Les deux discriminants sont-ils identiques ? {delta_direct == delta_vandermonde}")
