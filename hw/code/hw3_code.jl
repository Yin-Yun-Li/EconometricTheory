using XLSX, DataFrames
using LinearAlgebra, Statistics, Optim, ForwardDiff, Distributions, GLM
using CovarianceMatrices

# Part III.5
collegehookup = DataFrame(
    XLSX.readtable("hw/code/data/collegehookup.xlsx", "Sheet1")
)

# Source coding: 1 = divorced and 2 = not divorced.
# Recode to a dummy equal to one when the respondent's parents are divorced.
if all(x -> x in (1, 2), collegehookup.ParentsDivorce)
    collegehookup.ParentsDivorce .= Int.(
        collegehookup.ParentsDivorce .== 1
    )
end
@assert all(x -> x in (0, 1), collegehookup.ParentsDivorce)

# 3.5.1 Construct y and X
xnames = [
    :Gender,
    :Age,
    :Hisp,
    :Black,
    :Asian,
    :Native,
    :Mideast,
    :BMI,
    :BMI2,
    :college_dad,
    :college_mom,
    :hookup_highschool,
    :ParentsDivorce,
    :Siblings,
]

y = Int.(collegehookup.hookup_sum)
X = hcat(
    ones(length(y)),
    Matrix{Float64}(collegehookup[:, xnames]),
)

coefficient_names = vcat(:intercept, xnames)

# Poisson log-likelihood
# Each element of X * beta is x_i' * beta.
logfactorial(y_i::Integer) = sum(log, 1:y_i; init = 0.0)

function poisson_loglikelihood(
    beta::AbstractVector,
    y::AbstractVector,
    X::AbstractMatrix,
)
    @assert length(y) == size(X, 1)
    @assert length(beta) == size(X, 2)

    linear_index = X * beta

    return sum(
        y .* linear_index
        .- exp.(linear_index)
        .- logfactorial.(Int.(y))
    )
end

# Numerical maximization
poisson_nll(beta) = -poisson_loglikelihood(beta, y, X)

function gradient!(G, beta)
    G .= ForwardDiff.gradient(poisson_nll, beta)
end

function hessian!(H, beta)
    H .= ForwardDiff.hessian(poisson_nll, beta)
end

function bhhh(
    loglikelihood,
    beta_initial,
    y,
    X;
    max_iterations = 10_000,
    tolerance = 1e-8,
)
    beta = copy(beta_initial)

    for iteration in 1:max_iterations
        linear_index = X * beta
        conditional_mean = exp.(linear_index)
        scores = X .* (y .- conditional_mean)
        total_score = vec(sum(scores; dims = 1))

        if norm(total_score, Inf) < tolerance
            return (
                minimizer = beta,
                loglikelihood = loglikelihood(beta),
                converged = true,
                iterations = iteration - 1,
            )
        end

        bhhh_information = scores' * scores
        direction = (bhhh_information + 1e-10I) \ total_score

        current_loglikelihood = loglikelihood(beta)
        directional_derivative = dot(total_score, direction)
        step_size = 1.0

        while step_size > 1e-12
            beta_candidate = beta + step_size * direction
            candidate_loglikelihood = loglikelihood(beta_candidate)

            if isfinite(candidate_loglikelihood) &&
               candidate_loglikelihood >= current_loglikelihood +
                   1e-4 * step_size * directional_derivative
                break
            end

            step_size *= 0.5
        end

        if step_size <= 1e-12
            return (
                minimizer = beta,
                loglikelihood = current_loglikelihood,
                converged = false,
                iterations = iteration,
            )
        end

        beta_new = beta + step_size * direction

        if norm(beta_new - beta, Inf) < tolerance
            return (
                minimizer = beta_new,
                loglikelihood = loglikelihood(beta_new),
                converged = true,
                iterations = iteration,
            )
        end

        beta = beta_new
    end

    return (
        minimizer = beta,
        loglikelihood = loglikelihood(beta),
        converged = false,
        iterations = max_iterations,
    )
end

# No seed is needed because all methods below are deterministic conditional on
# the data, initial value, and optimization settings.
beta_initial = zeros(size(X, 2))
beta_initial[1] = log(mean(y))

optim_options = Optim.Options(
    iterations = 50_000,
    g_tol = 1e-8,
    x_abstol = 1e-10,
    f_reltol = 1e-10,
    show_trace = false,
)

newton_result = optimize(
    poisson_nll,
    gradient!,
    hessian!,
    beta_initial,
    Newton(),
    optim_options,
)

bhhh_result = bhhh(
    beta -> poisson_loglikelihood(beta, y, X),
    beta_initial,
    y,
    X,
)

nelder_mead_result = optimize(
    poisson_nll,
    beta_initial,
    NelderMead(),
    optim_options,
)

bfgs_result = optimize(
    poisson_nll,
    gradient!,
    beta_initial,
    BFGS(),
    optim_options,
)

beta_hat = Optim.minimizer(newton_result)
observed_information = ForwardDiff.hessian(poisson_nll, beta_hat)
vcov_beta_hat = inv(observed_information)
standard_errors = sqrt.(diag(vcov_beta_hat))

# Confirm the hand-coded MLE and obtain inference from GLM.jl.
glm_result = glm(X, y, Poisson(), LogLink())
glm_coefficient_table = coeftable(glm_result)
glm_estimates = coef(glm_result)
glm_standard_errors = stderror(glm_result)
glm_z_statistics = glm_coefficient_table.cols[
    glm_coefficient_table.teststatcol
]
glm_p_values = glm_coefficient_table.cols[
    glm_coefficient_table.pvalcol
]

glm_max_coefficient_difference = maximum(abs.(glm_estimates - beta_hat))
glm_max_standard_error_difference = maximum(
    abs.(glm_standard_errors - standard_errors)
)
@assert glm_max_coefficient_difference < 1e-4

group_cluster_standard_errors = stderror(
    CR1(collegehookup.greek_group),
    glm_result,
)
house_cluster_standard_errors = stderror(
    CR1(collegehookup.greek_house),
    glm_result,
)

group_cluster_df = length(unique(collegehookup.greek_group)) - 1
house_cluster_df = length(unique(collegehookup.greek_house)) - 1
group_cluster_p_values = 2 .* ccdf.(
    TDist(group_cluster_df),
    abs.(glm_estimates ./ group_cluster_standard_errors),
)
house_cluster_p_values = 2 .* ccdf.(
    TDist(house_cluster_df),
    abs.(glm_estimates ./ house_cluster_standard_errors),
)

coefficient_results = DataFrame(
    variable = string.(coefficient_names),
    estimate = glm_estimates,
    standard_error = glm_standard_errors,
    z_statistic = glm_z_statistics,
    p_value = glm_p_values,
    significant_at_5pct = glm_p_values .< 0.05,
    group_cluster_standard_error = group_cluster_standard_errors,
    group_cluster_p_value = group_cluster_p_values,
    house_cluster_standard_error = house_cluster_standard_errors,
    house_cluster_p_value = house_cluster_p_values,
)

method_estimates = [
    Optim.minimizer(newton_result),
    bhhh_result.minimizer,
    Optim.minimizer(nelder_mead_result),
    Optim.minimizer(bfgs_result),
]

method_comparison = DataFrame(
    method = ["Newton", "BHHH", "Nelder--Mead", "BFGS"],
    converged = [
        Optim.converged(newton_result),
        bhhh_result.converged,
        Optim.converged(nelder_mead_result),
        Optim.converged(bfgs_result),
    ],
    iterations = [
        Optim.iterations(newton_result),
        bhhh_result.iterations,
        Optim.iterations(nelder_mead_result),
        Optim.iterations(bfgs_result),
    ],
    loglikelihood = [
        -Optim.minimum(newton_result),
        bhhh_result.loglikelihood,
        -Optim.minimum(nelder_mead_result),
        -Optim.minimum(bfgs_result),
    ],
    max_abs_difference = [
        maximum(abs.(estimate - beta_hat)) for estimate in method_estimates
    ],
)

# Part III.6: leave-one-out peer exposure
function leave_one_out_mean(values)
    number_of_peers = length(values) - 1

    if number_of_peers == 0
        return fill(missing, length(values))
    end

    return (sum(values) .- values) ./ number_of_peers
end

transform!(
    groupby(collegehookup, :greek_house),
    :hookup_sum => leave_one_out_mean => :peer_hookup_house,
)

function estimate_peer_model(data, peer_variable, cluster_variable, xnames)
    estimation_data = dropmissing(data, [peer_variable])
    outcome = Int.(estimation_data.hookup_sum)
    regressors = hcat(
        ones(nrow(estimation_data)),
        Float64.(estimation_data[!, peer_variable]),
        Matrix{Float64}(estimation_data[:, xnames]),
    )

    model = glm(regressors, outcome, Poisson(), LogLink())
    estimates = coef(model)
    model_based_standard_errors = stderror(model)
    model_based_p_values = 2 .* ccdf.(
        Normal(),
        abs.(estimates ./ model_based_standard_errors),
    )
    clustered_standard_errors = stderror(
        CR1(estimation_data[!, cluster_variable]),
        model,
    )
    cluster_degrees_of_freedom =
        length(unique(estimation_data[!, cluster_variable])) - 1
    clustered_p_values = 2 .* ccdf.(
        TDist(cluster_degrees_of_freedom),
        abs.(estimates ./ clustered_standard_errors),
    )

    results = DataFrame(
        variable = string.(vcat(:intercept, :peer_exposure, xnames)),
        estimate = estimates,
        model_based_standard_error = model_based_standard_errors,
        model_based_p_value = model_based_p_values,
        clustered_standard_error = clustered_standard_errors,
        clustered_p_value = clustered_p_values,
    )

    return (
        model = model,
        results = results,
        observations = nrow(estimation_data),
        clusters = length(unique(estimation_data[!, cluster_variable])),
        loglikelihood = loglikelihood(model),
    )
end

house_peer_model = estimate_peer_model(
    collegehookup,
    :peer_hookup_house,
    :greek_house,
    xnames,
)

println(coefficient_results)
println(method_comparison)
println("House-level leave-one-out peer model:")
println(house_peer_model.results)
println(
    "N = ", house_peer_model.observations,
    ", clusters = ", house_peer_model.clusters,
    ", log-likelihood = ", house_peer_model.loglikelihood,
)
println(
    "Maximum absolute coefficient difference between hand-coded Newton " *
    "and GLM.jl: ",
    glm_max_coefficient_difference,
)
println(
    "Maximum absolute standard-error difference: ",
    glm_max_standard_error_difference,
)
