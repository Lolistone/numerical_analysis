using LinearAlgebra, CairoMakie
# Para rotar las superficies de forma interactiva cambiar CairoMakie por GLMakie

#---------------------------------------------------------------
# Grillas 1D
#---------------------------------------------------------------

function uniform_grid(N;a=0.0,b=1.0)
    return collect(range(a,b,length=N+1))
end

function shishkin_grid(N,ε)
    @assert N % 4 == 0 "N tiene que ser múltiplo de 4"
    λ = ε*log(N)
    @assert λ < 1/4 "λ = ε ln(N) = $λ no es menor que 1/4, la malla no es de Shishkin"

    x₁ = collect(range(0,λ,length=N÷4+1))
    x₂ = collect(range(λ,1-λ,length=N÷2+1))
    x₃ = collect(range(1-λ,1,length=N÷4+1))

    return vcat(x₁,x₂[2:end],x₃[2:end])
end

#---------------------------------------------------------------
# Mallador de rectángulos
#---------------------------------------------------------------

function tensor_mesh_Q1(x,y)

    nx = length(x)-1
    ny = length(y)-1

    nodes = zeros((nx+1)*(ny+1),2)
    boundary = Int[]
    for j=1:ny+1, i=1:nx+1
        k = i+(j-1)*(nx+1)
        nodes[k,1] = x[i]
        nodes[k,2] = y[j]
        if i==1 || i==nx+1 || j==1 || j==ny+1
            push!(boundary,k)
        end
    end

    elements = zeros(Int,nx*ny,4)
    e = 1
    for j=1:ny, i=1:nx
        n₁ = i+(j-1)*(nx+1)
        elements[e,:] = [n₁, n₁+1, n₁+1+(nx+1), n₁+(nx+1)]
        e = e+1
    end

    return nodes,elements,boundary
end

function rectangle_mesh_Q1(ε,N)
    x = shishkin_grid(N,ε)
    return tensor_mesh_Q1(x,x)
end

#---------------------------------------------------------------
# Gráficos (todo a partir de la matriz de nodos)
#---------------------------------------------------------------

function grid_from_nodes(nodes)
    x = unique(nodes[:,1])
    y = unique(nodes[:,2])
    @assert length(x)*length(y) == size(nodes,1) "los nodos no forman una malla tensorial"
    return x,y
end

function plot_mesh(nodes;title="")
    x,y = grid_from_nodes(nodes)
    fig = Figure()
    ax = Axis(fig[1,1],aspect=1,title=title)
    vlines!(ax,x,color=:black,linewidth=0.5)
    hlines!(ax,y,color=:black,linewidth=0.5)
    fig
end

function plot_surface(nodes,U;title="titulo")
    # función que grafica la superficie z = U, con U un vector con la numeración de los nodos
    x,y = grid_from_nodes(nodes)
    Z = reshape(U,length(x),length(y))
    fig = Figure()
    ax = Axis3(fig[1,1],title=title,xlabel="x",ylabel="y")
    surface!(ax,x,y,Z,colormap=:viridis)
    fig
end


