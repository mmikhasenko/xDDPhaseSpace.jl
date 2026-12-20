abstract type AbstractxDD end
# 
# methods with general implementation:
#  - decay_matrix_element_squared
#  - integrand_mapped_thr
#  - mapdalitzmethod
#  - ρ_thr
#  - masses
# 
#  no general implementation:
#  - ρ_tb
#  - obj2nt
#  - branch_points


mapdalitzmethod(d::AbstractxDD) = HookSqrtDalitzMapping{3}()
masses(d::AbstractxDD) = d.ms

#  _|              _|                                                _|      _|                      
#      _|_|_|    _|_|_|_|    _|_|      _|_|_|  _|  _|_|    _|_|_|  _|_|_|_|        _|_|    _|_|_|    
#  _|  _|    _|    _|      _|_|_|_|  _|    _|  _|_|      _|    _|    _|      _|  _|    _|  _|    _|  
#  _|  _|    _|    _|      _|        _|    _|  _|        _|    _|    _|      _|  _|    _|  _|    _|  
#  _|  _|    _|      _|_|    _|_|_|    _|_|_|  _|          _|_|_|      _|_|  _|    _|_|    _|    _|  
#                                          _|                                                        
#                                      _|_|                                                          

function integrand_mapped_thr(d::AbstractxDD, s, x)
    method = mapdalitzmethod(d)
    (σ3, σ2), jac = mapdalitz(method, x, masses(d), s)
    return decay_matrix_element_squared(d, s, σ3, σ2) / (2π * s) * jac
end

_check_rtol(rtol) = isfinite(rtol) && rtol > 0 ||
    throw(ArgumentError("rtol must be finite and positive"))

# Fallback for custom channels with a mapped integrand and no isobar contours.
function ρ_thr(d::AbstractxDD, m::Complex; rtol = Cuba.RTOL)
    _check_rtol(rtol)
    integrand(x, f) = f[1:2] .= reim(integrand_mapped_thr(d, m^2, x))
    result = cuhre(integrand, 2, 2; rtol)
    result.fail == 0 || @warn "Cuhre did not converge" error=result.error evaluations=result.neval maxlog=1
    v = result.integral
    complex(v...) / (8π)^2
end

function ρ_thr(d::AbstractxDD, m::Real; rtol = Cuba.RTOL)
    _check_rtol(rtol)
    m <= sum(masses(d)) && return 0.0
    integrand(x, f) = f[1] = real(integrand_mapped_thr(d, m^2, x))
    result = cuhre(integrand, 2, 1; rtol)
    result.fail == 0 || @warn "Cuhre did not converge" error=result.error evaluations=result.neval maxlog=1
    v = result.integral
    v[1] / (8π)^2
end
