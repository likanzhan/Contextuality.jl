using DataFrames

"""
    pVector(N, vals; Bernoulli = false)

Use `vals` to create a `pvector`` of rank `N`
`Bernoulli=false`

"""
function pVector(N, vals; Bernoulli = false, AliceBob = false)
    ## 0. Check
    (length(vals) == N * 4 ) || error("vals length not equal $(N*4)")

    ## 1. Create Rows and Columns
    res = Bernoulli ? [0, 1] : [-1, 1]
    inputMatrix = allcombinations(DataFrame; :ID => 1:N,
        [Pair(Symbol("R$(x)"), res) for x in 1:2]...)
    transform!(inputMatrix,
        :ID => ByRow(x -> "R$(x)_")               => :ConteXt,
        :ID => ByRow(x -> "R$(x)$(x)")            => :RXX,
        :ID => ByRow(x -> "R$(x)$(oplus(x, N))")  => :RXP,
        :ID => ByRow(x -> "R$(ominus(x, N))$(x)") => :RMX
        )
    
    ### 2. Change label systems, Dzhafarov, Zhang, & Kujala. (2016). Philos. Transact. A Math. Phys. Eng. Sci., 374(2058)
    (N == 4) && AliceBob && replace!.(
        [inputMatrix.RXX, inputMatrix.RXP, inputMatrix.RMX], 
        "R11" => "A11", "R12" => "B11", 
        "R22" => "B21", "R23" => "A21", 
        "R33" => "A22", "R34" => "B22",
        "R44" => "B12", "R41" => "A12"
    )

    ### 3. Order and select
    sort!(inputMatrix, [:ID, order(:R1, rev=true), order(:R2, rev=true)])
    select!(inputMatrix, [:ConteXt, :RXX, :RXP, :RMX, :R1, :R2])

    ### 4. Add pvalues
    insertcols!(inputMatrix, "Prob" => vals)

    ### 5. Calculate Values
    pMatrix = combine(groupby(inputMatrix, [:ConteXt, :RXX, :RXP, :RMX]),
        [:R1, :R2, :Prob] => ((x, y, z) ->        x'z) => :RXXM,
        [:R1, :R2, :Prob] => ((x, y, z) ->        y'z) => :RXPM,
        [:R1, :R2, :Prob] => ((x, y, z) -> (x .* y)'z) => :RXXXP
    )

    function CouplProb(RXP, RMX, RXXM, RXPM)
        vvs = []
        for (rxxi, rxxv) in enumerate(RXXM)
            rmxi = findall(==(RMX[rxxi]), RXP)[]
            rmxv = RXPM[rmxi]
            push!(vvs, [rxxv, rmxv])
        end
        return vvs
    end

    transform!(pMatrix, [:RXP, :RMX, :RXXM, :RXPM] => (CouplProb) => :RXXMX)

    ## 6. Return
    return (input = inputMatrix, output = pMatrix)
end

"""
    SP(N, vals; Bernoulli = false)

return split `p` vector, i.e., pl, pb, pc

"""
function SP(N, vals; Bernoulli = false)
    pv = pVector(N, vals; Bernoulli)
    pl = [1; pv[2][:, "RXXM"]; pv[2][:, "RXPM"]] # Low-order marginals
    pb = pv[2][:, "RXXXP"]                       # Bunch-probabilities
    pc = map(minimum, pv[2][:, "RXXMX"])         # Connection Probabilities
    return pl, pb, pc
end
