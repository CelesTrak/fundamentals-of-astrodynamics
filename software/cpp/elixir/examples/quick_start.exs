alias Vallado.SGP4

line1 = "1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753"
line2 = "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667"

{:ok, satellite} = SGP4.from_tle(line1, line2)
{:ok, position, velocity} = SGP4.propagate(satellite, 0)
IO.inspect(position, label: "TEME position (km)")
IO.inspect(velocity, label: "TEME velocity (km/s)")

states = SGP4.propagate_many(satellite, [0, 20, 40, 60])
true = Enum.all?(states, &match?({:ok, _, _}, &1))

{:ok, _, _} =
  SGP4.propagate_at(satellite, ~U[2000-06-27 18:50:19.733568Z])

{_tumin, mu, _radius, _xke, _j2, _j3, _j4, _ratio} =
  SGP4.getgravconst(:wgs72)

{_p, _a, eccentricity, _i, _node, _argp, _nu, _m, _u, _lon, _peri} =
  SGP4.rv2coe(position, velocity, mu)

IO.inspect(eccentricity, label: "Osculating eccentricity")
