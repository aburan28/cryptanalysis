#!/usr/bin/env julia

# Extract exact roots from the non-unit P-224 Tian Groebner basis.
#
# The input is the line-oriented basis emitted by p224_signed_root_groebner.py's
# Julia backend.  Root extraction uses multiplication matrices in the finite
# quotient algebra instead of a second, much slower direct lexicographic F4
# computation.  Each ROOT line contains the six primitive-basis coefficients
# of x1,y1,x2,y2,x3,y3,t, in that order.  Roots may split over
# F_(p^6) itself or one common quadratic/cubic extension of that field.

using Nemo, Groebner

length(ARGS) == 1 || error("usage: p224_basis_root_extract.jl BASIS.txt")

p = ZZ(26959946667150639794667015087019630673557916260026308143510066298881)
Fp = GF(p)
Ta, z = polynomial_ring(Fp, "z")
minpoly = (
    Ta(1814719071967144155816658424226844349030515364313484975448573564558)
    + Ta(2600483117521653291559673603538177218990851851428309188369532467030) * z
    + Ta(2741215793408779953077864820487604726466127771523764259166945951401) * z^2
    + Ta(10956625903982576206150322001968222157451445677332334008064403046247) * z^3
    + Ta(11091365249465367525396264135845251131324990780716503410258501985308) * z^4
    + z^6
)
K, a = finite_field(minpoly, "a")
R, generators = polynomial_ring(
    K,
    ["x1", "y1", "x2", "y2", "x3", "y3", "t"],
    internal_ordering=:degrevlex,
)
x1, y1, x2, y2, x3, y3, t = generators

function load_basis(path)
    result = elem_type(R)[]
    for line in readlines(path)
        parts = split(line, "="; limit=2)
        length(parts) == 2 || error("invalid basis line")
        push!(result, eval(Meta.parse(parts[2])))
    end
    return result
end

G = load_basis(ARGS[1])
Groebner.isgroebner(G; ordering=Groebner.DegRevLex()) || error("input is not a Groebner basis")
Q = Groebner.quotient_basis(G; ordering=Groebner.DegRevLex())
n = length(Q)
println("__QUOTIENT_DIMENSION__")
println(n)

function quotient_vector(poly)
    nf = Groebner.normalform(G, poly; ordering=Groebner.DegRevLex())
    vector = [zero(K) for _ in 1:n]
    for (monomial, coefficient) in zip(monomials(nf), coefficients(nf))
        index = findfirst(==(monomial), Q)
        index === nothing && error("normal form contains a monomial outside the quotient basis")
        vector[index] += coefficient
    end
    return vector
end

function multiplication_matrix(poly)
    matrix = zero_matrix(K, n, n)
    for column in 1:n
        vector = quotient_vector(poly * Q[column])
        for row in 1:n
            matrix[row, column] = vector[row]
        end
    end
    return matrix
end

one_index = findfirst(==(one(R)), Q)
one_index === nothing && error("quotient basis omits one")
variable_vectors = [quotient_vector(variable) for variable in generators]

# Use one deterministic linear form.  If its characteristic polynomial has no
# coefficient-field roots but consists of irreducibles of one common supported
# degree, pass to the unique extension of that degree.
function find_separating_form()
    seed = 1
    linear_form = sum(
        (K((seed + 1)^index) * variable for (index, variable) in enumerate(generators));
        init=zero(R),
    )
    matrix = multiplication_matrix(linear_form)
    S, lambda = polynomial_ring(K, "lambda")
    polynomial = charpoly(S, matrix)
    candidate_roots = roots(polynomial)
    if length(candidate_roots) == n && length(unique(candidate_roots)) == n
        println("__SEPARATING_SEED__")
        println(seed)
        return K, matrix, candidate_roots, polynomial, nothing, nothing
    end

    factors = sort([polynomial_factor for (polynomial_factor, _) in factor(polynomial)]; by=string)
    degrees = sort(degree.(factors))
    println("__BASE_FACTOR_DEGREES__")
    println(join(degrees, ","))
    length(unique(degrees)) == 1 ||
        error("separating polynomial factors have mixed extension degrees")
    extension_degree = first(degrees)
    extension_degree in (2, 3) ||
        error("unsupported separating-field degree $(extension_degree)")

    quadratic = first(factors)
    L, b = finite_field(quadratic, "b")
    extension_matrix = change_base_ring(L, matrix)
    SL, mu = polynomial_ring(L, "mu")
    extension_polynomial = charpoly(SL, extension_matrix)
    extension_roots = roots(extension_polynomial)
    length(extension_roots) == n || error("quadratic extension does not contain every root")
    length(unique(extension_roots)) == n || error("linear form does not separate quotient points")
    println("__SEPARATING_SEED__")
    println(seed)
    println("__ROOT_FIELD_DEGREE_OVER_COEFFICIENT_FIELD__")
    println(extension_degree)
    return L, extension_matrix, extension_roots, extension_polynomial, S, quadratic
end

root_field, separating_matrix, separating_roots, separating_charpoly, extension_ring, extension_modulus =
    find_separating_form()
println("__CHARPOLY_DEGREE__")
println(degree(separating_charpoly))

identity = identity_matrix(root_field, n)

function evaluate_vector(vector, eigenvector)
    numerator = sum(
        (root_field(vector[index]) * eigenvector[index] for index in 1:n);
        init=zero(root_field),
    )
    return numerator / eigenvector[one_index]
end

function coefficient_field_coefficients(value)
    representative = lift(Ta, value)
    return [string(lift(ZZ, coeff(representative, index))) for index in 0:5]
end

function root_field_coefficients(value)
    if extension_ring === nothing
        return coefficient_field_coefficients(K(value))
    end
    representative = lift(extension_ring, value)
    return vcat([
        coefficient_field_coefficients(coeff(representative, index))
        for index in 0:(degree(extension_modulus) - 1)
    ]...)
end

if extension_modulus !== nothing
    println("__ROOT_FIELD_MODULUS__")
    encoded_modulus = [
        join(coefficient_field_coefficients(coeff(extension_modulus, index)), ",")
        for index in 0:degree(extension_modulus)
    ]
    println(join(encoded_modulus, ";"))
end

root_basis = [
    map_coefficients(coefficient -> root_field(coefficient), polynomial)
    for polynomial in G
]

function extract_roots()
    root_count = 0
    for eigenvalue in separating_roots
        nullity, kernel = nullspace(transpose(separating_matrix) - eigenvalue * identity)
        nullity == 1 || error("separating eigenvalue has nullity $(nullity)")
        eigenvector = [kernel[index, 1] for index in 1:n]
        iszero(eigenvector[one_index]) && error("evaluation eigenvector vanishes at one")
        values = [evaluate_vector(vector, eigenvector) for vector in variable_vectors]
        all(iszero(evaluate(polynomial, values)) for polynomial in root_basis) ||
            error("extracted root fails basis")
        root_count += 1
        encoded = [join(root_field_coefficients(value), ",") for value in values]
        println("ROOT[", root_count, "]=", join(encoded, ";"))
    end
    return root_count
end

root_count = extract_roots()
println("__ROOT_COUNT__")
println(root_count)
