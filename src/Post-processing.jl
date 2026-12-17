function getEPlist(casename::String, twist::Int, phase::Int; basedir=".")
    epfiledirs = []
    for i in 1:5
        dir = joinpath(basedir, @sprintf("%s/%03ddeg/%03d/%d", casename, twist, phase, i))
        if isdir(dir)
            if i == 1
                append!(epfiledirs, filter(!contains("EP_99999.bin"), filter(contains(r"EP_*"), readdir(realpath(dir), join=true))))
            else
                ep_head = joinpath(dir, "EP_00000.bin")
                if !isfile(ep_head)
                    break
                end
                ep1 = open_EP(epfiledirs[end])
                ep2 = open_EP(ep_head)
                if ep1.η == ep2.η
                    append!(epfiledirs, filter(!contains("EP_00000.bin"), filter(!contains("EP_99999.bin"), filter(contains(r"EP_*"), readdir(realpath(dir), join=true)))))
                else
                    append!(epfiledirs, filter(!contains("EP_99999.bin"), filter(contains(r"EP_*"), readdir(realpath(dir), join=true))))
                end
            end
        end
    end
    epfiledirs
end

getEPlist(s::PostProcessSetting; basedir=".") = getEPlist(s.casename, s.twist, s.phase)

function export_nc_ep(s::PostProcessSetting; basedir=".", force=false)
    dir = joinpath(basedir, @sprintf("%s/%03ddeg", s.casename, s.twist))
    fname = joinpath(dir, "ep.nc")
    phases = [0, 90, 180, 270]
    epl = [getEPlist(s.casename, s.twist, p) for p in phases]
    if any(length.(epl) .< s.nt) && !force
        @warn "Not enough EP files! (Found $(length.(epl)), required $(s.nt))"
        return
    end
    if isfile(fname)
        @warn "NC file exists!"
        return
    end

    mktemp(dir) do path, _
        ds = NCDataset(path, "c")
        defDim(ds, "x", s.nx)
        defDim(ds, "y", s.ny)
        defDim(ds, "t", s.nt)
        ds.attrib["casename"] = s.casename
        ds.attrib["twist"] = s.twist
        ds.attrib["twist_model"] = s.twist_model
        defVar(ds, "Lx", s.Lx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "Ly", s.Ly, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dx", s.dx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dy", s.dy, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dt", s.dt, (), attrib=OrderedDict("units" => "s",))
        defVar(ds, "amplitude", s.amp, (), attrib=OrderedDict("units" => "m",))

        for i in 1:4
            η = zeros(s.nt, s.nx, s.ny)
            ϕ = zeros(s.nt, s.nx, s.ny)
            Threads.@threads for t in 1:s.nt
                local ep = open_EP(epl[i][t])
                @views η[t, :, :] = ep.η
                @views ϕ[t, :, :] = ep.ϕ
            end

            defVar(ds, @sprintf("eta%03d", phases[i]), η, ("t", "x", "y"), attrib=OrderedDict(
                "units" => "m",
            ))
            defVar(ds, @sprintf("phi%03d", phases[i]), ϕ, ("t", "x", "y"), attrib=OrderedDict(
                "units" => "m²/s",
            ))
        end

        close(ds)
        mv(path, fname)
        @info @sprintf("Write complete for ep.nc %s(%ddeg twist)", s.casename, s.twist)
    end
end

function hilbert_reflect(data; num_pad=50)
    if num_pad > length(data)
        @error "Padding larger than original array"
    end
    data_padded = zeros(length(data) + 2 * num_pad)
    data_padded[num_pad+1:end-num_pad] = data
    data_padded[1:num_pad] = data[num_pad+1:-1:1+1]
    data_padded[end-num_pad+1:end] = data[end-1:-1:end-num_pad+1-1]
    hilbert_padded = hilbert(data_padded)
    return hilbert_padded[num_pad+1:end-num_pad]
end

function export_nc_hilbert(s::PostProcessSetting; basedir=".")
    phases = [0, 90, 180, 270]
    dir = joinpath(basedir, @sprintf("%s/%03ddeg", s.casename, s.twist))
    fname = joinpath(dir, "hilbert.nc")
    if isfile(fname)
        @warn "hilbert.nc already exists!"
        return
    end
    mktemp(dir) do path, _
        ds = NCDataset(path, "c")
        defDim(ds, "x", s.nx)
        defDim(ds, "y", s.ny)
        defDim(ds, "t", s.nt)
        ds.attrib["title"] = "hilbert transform"
        ds.attrib["casename"] = s.casename
        ds.attrib["twist"] = s.twist
        ds.attrib["twist_model"] = s.twist_model
        defVar(ds, "Lx", s.Lx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "Ly", s.Ly, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dx", s.dx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dy", s.dy, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dt", s.dt, (), attrib=OrderedDict("units" => "s",))
        defVar(ds, "amplitude", s.amp, (), attrib=OrderedDict("units" => "m",))
        f_input = joinpath(dir, "ep.nc")
        if !isfile(f_input)
            @warn "ep.nc does not exist"
            return
        end
        ds_ep = NCDataset(f_input)
        for i in 1:4
            η = Array(ds_ep[@sprintf("eta%03d", phases[i])])
            ϕ = Array(ds_ep[@sprintf("phi%03d", phases[i])])
            η_hilbert = imag.(mapslices(hilbert_reflect, η; dims=1))
            ϕ_hilbert = imag.(mapslices(hilbert_reflect, ϕ; dims=1))

            defVar(ds, @sprintf("eta%03d", phases[i]), η_hilbert, ("t", "x", "y"), attrib=OrderedDict(
                "units" => "m",
            ))
            defVar(ds, @sprintf("phi%03d", phases[i]), ϕ_hilbert, ("t", "x", "y"), attrib=OrderedDict(
                "units" => "m²/s",
            ))
        end
        close(ds)
        mv(path, fname)
        @info @sprintf("Write complete for hilbert.nc: %s(%ddeg twist, phase=%d)", s.casename, s.twist, s.phase)
    end
end

function calc_argmax(s::PostProcessSetting)
    epl = getEPlist(s)
    emax = 0
    emaxloc = nothing
    emaxt = 0
    for (i, ep) in enumerate(epl[1:s.nt])
        e = open_EP(ep).η
        if maximum(e) > emax
            emaxloc = argmax(e)
            emax = maximum(e)
            emaxt = i
        end
    end
    (emaxt, Tuple(emaxloc)...)
end


function export_nc_4phase(s::PostProcessSetting; basedir=".")
    dir = joinpath(basedir, @sprintf("%s/%03ddeg", s.casename, s.twist))
    f_input = joinpath(dir, "ep.nc")
    fh_input = joinpath(dir, "hilbert.nc")
    if !isfile(f_input)
        @warn "ep.nc does not exist"
        return
    end
    if !isfile(fh_input)
        @warn "hilbert.nc does not exist"
        return
    end
    ds_ep = NCDataset(f_input)
    ds_eph = NCDataset(fh_input)

    fname = joinpath(dir, "4p.nc")
    if isfile(fname)
        @warn "4p.nc already exists!"
        return
    end
    mktemp(dir) do path, _
        ds = NCDataset(path, "c")
        defVar(ds, "dt", s.dt, (), attrib=OrderedDict("units" => "s",))
        ds.attrib["twist_model"] = s.twist_model
        defDim(ds, "x", s.nx)
        defDim(ds, "y", s.ny)
        defDim(ds, "t", s.nt)
        ds.attrib["title"] = "4 phase decomposition"
        ds.attrib["casename"] = s.casename
        ds.attrib["twist"] = s.twist
        defVar(ds, "Lx", s.Lx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "Ly", s.Ly, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dx", s.dx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dy", s.dy, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "amplitude", s.amp, (), attrib=OrderedDict("units" => "m",))

        for var in ["eta", "phi"]
            v000 = ds_ep["$(var)000"] |> Array
            v090 = ds_ep["$(var)090"] |> Array
            v180 = ds_ep["$(var)180"] |> Array
            v270 = ds_ep["$(var)270"] |> Array
            v090h = ds_eph["$(var)090"] |> Array
            v270h = ds_eph["$(var)270"] |> Array
            for i in 1:4
                v = @match i begin
                    1 => (v000 .- v090h .- v180 .+ v270h) ./ 4
                    2 => (v000 .- v090 .+ v180 .- v270) ./ 4
                    3 => (v000 .+ v090h .- v180 .- v270h) ./ 4
                    4 => (v000 .+ v090 .+ v180 .+ v270) ./ 4
                end
                unit = @match var begin
                    "eta" => "m"
                    "phi" => "m²/s"
                end
                defVar(ds, "$var$i", v, ("t", "x", "y"), attrib=OrderedDict(
                    "units" => unit,
                ))
            end
        end
        close(ds)
        mv(path, fname)
        @info @sprintf("Write complete for 4p.nc %s", s.casename)
    end
end

function export_nc_kinematics(s::PostProcessSetting; basedir=".")
    dir = joinpath(basedir, @sprintf("%s/%03ddeg", s.casename, s.twist))
    fname = joinpath(dir, "kinematics.nc")
    phases = [0, 90, 180, 270]
    if isfile(fname)
        @warn "NC file exists!"
        return
    end

    mktemp(dir) do path, _
        ds = NCDataset(path, "c")
        ds.attrib["casename"] = s.casename
        ds.attrib["twist"] = s.twist
        ds.attrib["twist_model"] = s.twist_model
        defVar(ds, "Lx", s.Lx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "Ly", s.Ly, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dx", s.dx, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dy", s.dy, (), attrib=OrderedDict("units" => "m",))
        defVar(ds, "dt", s.dt, (), attrib=OrderedDict("units" => "s",))
        defVar(ds, "amplitude", s.amp, (), attrib=OrderedDict("units" => "m",))

        for i in 1:4
            phase_str = @sprintf("%03d", phases[i])
            kf_path = joinpath(basedir, @sprintf("%s/%03ddeg/%s/1/Kinematics01.bin", s.casename, s.twist, phase_str))
            kf::KinematicsFile = open_Kinematics(kf_path)
            if i == 1
                defDim(ds, "x", kf.nx)
                defDim(ds, "y", kf.ny)
                defDim(ds, "z", kf.nz)
                defDim(ds, "t", kf.nt)
                defVar(ds, "x", kf.x[:, 1], ("x",), attrib=OrderedDict("units" => "m"))
                defVar(ds, "y", kf.y[1, :], ("y",), attrib=OrderedDict("units" => "m"))
                defVar(ds, "t", kf.t, ("t",), attrib=OrderedDict("units" => "s"))
            end
            defVar(ds, "eta$phase_str", kf.eta, ("t", "x", "y"), attrib=OrderedDict("units" => "m"))
            defVar(ds, "phi$phase_str", kf.phi[:, :, :, :], ("t", "z", "x", "y"), attrib=OrderedDict("units" => "m²/s"))
            defVar(ds, "u$phase_str", kf.u[:, :, :, :], ("t", "z", "x", "y"), attrib=OrderedDict("units" => "m/s"))
            defVar(ds, "v$phase_str", kf.v[:, :, :, :], ("t", "z", "x", "y"), attrib=OrderedDict("units" => "m/s"))
            defVar(ds, "w$phase_str", kf.w[:, :, :, :], ("t", "z", "x", "y"), attrib=OrderedDict("units" => "m/s"))
            defVar(ds, "uz$phase_str", kf.uz[:, :, :, :], ("t", "z", "x", "y"), attrib=OrderedDict("units" => "m/s"))
            defVar(ds, "vz$phase_str", kf.vz[:, :, :, :], ("t", "z", "x", "y"), attrib=OrderedDict("units" => "m/s"))
            defVar(ds, "wz$phase_str", kf.wz[:, :, :, :], ("t", "z", "x", "y"), attrib=OrderedDict("units" => "m/s"))
        end

        close(ds)
        mv(path, fname)
        @info @sprintf("Write complete for kinematics.nc %s(%ddeg twist)", s.casename, s.twist)
    end
end

function interp_vel(vel, zs, xgrid, ygrid, zgrid)
    @assert length(size(vel)) == 3
    (nz, nx, ny) = size(vel)
    vels = zeros(length(zgrid), length(xgrid), length(ygrid))
    for xi = 1:nx, yi = 1:ny
        itp_vel = extrapolate(interpolate(zs[:, xi, yi], vel[:, xi, yi], FritschCarlsonMonotonicInterpolation()), NaN)
        vels[:, xi, yi] = itp_vel.(zgrid)
    end
    vels
end

function calc_zs(eta, nz, depth)
    sigma = sin.(π * ((0:nz-1) ./ (2 * (nz - 1))))
    zs = zeros((nz, size(eta)...))
    for (ind, e) in pairs(eta)
        e = eta[ind]
        zs[:, ind] = (depth + e) .* sigma
    end
    zs
end

function calc_phase_correction(nx, ny, dx, dy, kmaxx, kmaxy, eta1, t)
    c = fft(ifftshift(eta1[t, :, :]))
    cs = fftshift(c) * 2 / (nx * ny)
    x = fftshift(fftfreq(nx, 1 / dx)) * 2 * pi
    y = fftshift(fftfreq(ny, 1 / dy)) * 2 * pi
    cs_trunc = cs[abs.(x).<=kmaxx, abs.(y).<=kmaxy]
    rad = rem2pi.(angle.(cs_trunc), RoundNearest)
    nkx, nky = size(cs_trunc)
    target = zeros(nkx, nky)
    return target .- rad
end