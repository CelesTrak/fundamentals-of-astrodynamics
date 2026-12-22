defmodule Vallado.FramesGPTest do
  use ExUnit.Case, async: true
  alias Vallado.{Frames, SGP4, GP, TestFixtures}

  test "GP initialization agrees with TLE reference propagation in near/deep space" do
    for id <- ["00005", "04632", "08195", "24208"] do
      tle = TestFixtures.satellite(id)
      i = SGP4.info(tle)
      {y, m, d, h, min, s} = SGP4.invjday(i.epoch_jd, i.epoch_fraction)

      epoch =
        DateTime.new!(
          Date.new!(y, m, d),
          Time.new!(h, min, trunc(s), {round((s - trunc(s)) * 1_000_000), 6})
        )

      degrees = 180 / :math.pi()

      {:ok, gp} =
        GP.from_elements(%{
          epoch: epoch,
          eccentricity: i.eccentricity,
          inclination_deg: i.inclination_rad * degrees,
          raan_deg: i.raan_rad * degrees,
          arg_pericenter_deg: i.argument_of_perigee_rad * degrees,
          mean_anomaly_deg: i.mean_anomaly_rad * degrees,
          mean_motion_rev_d: i.mean_motion_rad_min * 1440 / (2 * :math.pi()),
          bstar: i.bstar
        })

      for t <- [-1440, 0, 120, 1440] do
        {:ok, r, v} = SGP4.propagate(tle, t)
        {:ok, rg, vg} = SGP4.propagate(gp, t)
        assert_vector(r, rg, 0.0001)
        assert_vector(v, vg, 0.000001)
      end
    end
  end

  test "TEME rotation and Earth spin match analytic J2000 frame solution" do
    r = {7000, 1000, 2000}
    v = {1, 7, 2}
    # Before Vallado's post-1997 correction cutoff: pure GMST rotation.
    utc = ~U[1990-01-01 00:00:00Z]
    {jd, f} = SGP4.jday(1990, 1, 1, 0, 0, 0)
    theta = SGP4.gstime(jd + f)
    c = :math.cos(theta)
    s = :math.sin(theta)
    x = 7000 * c + 1000 * s
    y = -7000 * s + 1000 * c
    expected_v = {c + 7 * s + 7.292115e-5 * y, -s + 7 * c - 7.292115e-5 * x, 2}
    {rf, vf} = Frames.approximate(r, v, utc)
    assert_vector(rf, {x, y, 2000}, 1.0e-8)
    assert_vector(vf, expected_v, 1.0e-9)
  end

  test "explicit polar motion and UT1 affect conversion and preserve position norm" do
    r = {7000, 1000, 2000}
    v = {1, 7, 2}
    utc = ~U[2026-10-07 00:00:00Z]
    {r0, _} = Frames.approximate(r, v, utc)

    {r1, _} =
      Frames.teme_to_ecef(r, v, utc, %{
        dut1_s: 0.5,
        tt_minus_utc_s: 69.184,
        lod_s: 0.001,
        xp_rad: 1.0e-6,
        yp_rad: -2.0e-6
      })

    assert r0 != r1
    assert_in_delta SGP4.mag(r1), SGP4.mag(r), 1.0e-8
  end

  test "WGS84 equator, poles, altitude and non-axis geodetic round trip" do
    assert %{latitude_deg: 0.0, longitude_deg: 0.0, altitude_km: 0.0} ==
             Frames.geodetic({6378.137, 0, 0})

    pole = Frames.geodetic({0, 0, 6356.752314245179})
    assert_in_delta pole.latitude_deg, 90, 1.0e-9
    assert_in_delta pole.altitude_km, 0, 1.0e-9
    lat = 68 * :math.pi() / 180
    lon = -170 * :math.pi() / 180
    n = 6378.137 / :math.sqrt(1 - 0.0066943799901413165 * :math.sin(lat) ** 2)

    p =
      {(n + 700) * :math.cos(lat) * :math.cos(lon), (n + 700) * :math.cos(lat) * :math.sin(lon),
       (n * (1 - 0.0066943799901413165) + 700) * :math.sin(lat)}

    geo = Frames.geodetic(p)
    assert_in_delta geo.latitude_deg, 68, 1.0e-9
    assert_in_delta geo.longitude_deg, -170, 1.0e-9
    assert_in_delta geo.altitude_km, 700, 1.0e-8
    assert_raise ArgumentError, fn -> Frames.geodetic({0, 0, 0}) end
  end

  test "native GP and EOP reject invalid physical ranges" do
    assert_raise ArgumentError, fn ->
      Vallado.Native.init_gp(2_451_545.0, 0.0, 1.1, 0.0, 0.0, 0.0, 0.0, 0.1, 0.0)
    end

    assert_raise ArgumentError, fn ->
      Vallado.Native.teme_ecef(
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 2_451_545.0, 0.0, 1.0, 0.0}
      )
    end
  end

  defp assert_vector(a, b, tolerance),
    do:
      Enum.zip(Tuple.to_list(a), Tuple.to_list(b))
      |> Enum.each(fn {x, y} -> assert_in_delta x, y, tolerance end)
end
