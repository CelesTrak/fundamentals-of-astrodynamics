defmodule Vallado.SGP4Test do
  use ExUnit.Case, async: true
  alias Vallado.SGP4, as: S
  alias Vallado.TestFixtures, as: F

  test "tutorial quick-start example runs against the built NIF" do
    output =
      ExUnit.CaptureIO.capture_io(fn ->
        Code.eval_file(Path.expand("../examples/quick_start.exs", __DIR__))
      end)

    assert output =~ "TEME position (km)"
    assert output =~ "Osculating eccentricity"
  end

  # All numerical tolerances are absolute, including the published TEME test.
  test "grav_constants_exposed" do
    constants = S.gravity_models()
    assert constants.wgs72 != constants.wgs84
    assert Map.values(constants) |> Enum.sort() == [0, 1, 2]
  end

  test "getgravconst_wgs72" do
    {tumin, mu, re, _xke, j2, _j3, _j4, _ratio} = S.getgravconst(:wgs72)
    assert_in_delta re, 6378.135, 1.0e-3
    assert_in_delta mu, 398_600.8, 1.0e-1
    assert tumin > 0
    assert_in_delta j2, 0.001082616, 1.0e-9
  end

  test "jday_known_value" do
    {jd, fraction} = S.jday(2000, 1, 1, 12, 0, 0.0)
    assert_in_delta jd + fraction, 2_451_545.0, 1.0e-6
  end

  test "jday_invjday_roundtrip" do
    {jd, fraction} = S.jday(2023, 7, 14, 6, 30, 15.5)
    {2023, 7, 14, 6, 30, seconds} = S.invjday(jd, fraction)
    assert_in_delta seconds, 15.5, 1.0e-6
  end

  test "days2mdhms" do
    {2, 29, 12, 0, seconds} = S.days2mdhms(2024, 60.5)
    assert_in_delta seconds, 0, 1.0e-6
  end

  test "gstime_range" do
    angle = S.gstime(2_451_545.0)
    assert angle >= 0 and angle < 2 * :math.pi()
  end

  test "mag" do
    assert_in_delta S.mag([3.0, 4.0, 0.0]), 5, 1.0e-6
  end

  test "dot" do
    assert_in_delta S.dot([1.0, 2.0, 3.0], [4.0, 5.0, 6.0]), 32, 1.0e-6
  end

  test "cross" do
    assert_vec(S.cross([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), {0, 0, 1}, 1.0e-6)
  end

  test "angle_perpendicular" do
    assert_in_delta S.angle([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]), :math.pi() / 2, 1.0e-9
  end

  test "double3_input_validation" do
    assert_raise ArgumentError, fn -> S.mag([1.0, 2.0]) end
  end

  test "twoline2rv_parses_satnum" do
    info = S.info(F.satellite())
    assert info.error == 0
    assert info.satnum == "00005"
  end

  test "sgp4_regression_t0" do
    sat = F.satellite()
    assert {:ok, r, v} = S.propagate(sat, 0.0)
    assert S.info(sat).error == 0
    assert_vec(r, {7022.46529266, -1400.08296755, 0.03995155}, 1.0e-2)
    assert_vec(v, {1.893841015, 6.405893759, 4.534807250}, 1.0e-5)
  end

  test "sgp4_propagation_stable" do
    sat = F.satellite()

    for minutes <- 0..720//20 do
      assert {:ok, r, v} = S.propagate(sat, minutes)
      assert S.info(sat).error == 0
      assert S.mag(r) > 6900 and S.mag(r) < 10400
      # BEAM cannot represent NaN/Inf floats; also require bounded values.
      assert Enum.all?(Tuple.to_list(r) ++ Tuple.to_list(v), &(is_float(&1) and abs(&1) < 1.0e10))
    end
  end

  test "rv2coe_recovers_eccentricity" do
    {:ok, r, v} = S.propagate(F.satellite(), 0)
    {_, mu, _, _, _, _, _, _} = S.getgravconst()
    {_, _, e, i, _, _, _, _, _, _, _} = S.rv2coe(r, v, mu)
    assert_in_delta e, 0.1859667, 5.0e-3
    assert_in_delta i * 180 / :math.pi(), 34.2682, 0.1
  end

  for {id, method} <- [{"00005", "n"}, {"04632", "d"}, {"08195", "d"}, {"24208", "d"}] do
    test "published TEME ephemeris #{id}, including nonzero times" do
      sat = F.satellite(unquote(id))
      assert S.info(sat).method == unquote(method)
      states = F.published_states(unquote(id))
      assert length(states) > 1

      for {t, r_expected, v_expected} <- states do
        assert {:ok, r, v} = S.propagate(sat, t)
        assert_vec(r, r_expected, 1.0e-6)
        assert_vec(v, v_expected, 1.0e-8)
      end
    end
  end

  test "batches preserve order, negative time and repeated epochs without mutation" do
    sat = F.satellite("08195")
    before = S.info(sat)
    times = [2880, -1440, 120, 0, 2880, -60]
    expected = Enum.map(times, &S.propagate(sat, &1))
    assert S.propagate_many(sat, times) == expected
    assert S.propagate_many(sat, []) == []
    assert S.info(sat) == before
  end

  test "one deep-space resource can be shared by concurrent processes" do
    sat = F.satellite("08195")
    times = [2880, -1440, 0, 120, 4320, -60]
    expected = S.propagate_many(sat, times)

    results =
      Task.async_stream(1..96, fn _ -> S.propagate_many(sat, times) end,
        max_concurrency: 12,
        timeout: 10_000
      )

    assert Enum.all?(results, fn result -> result == {:ok, expected} end)
  end

  test "UTC propagation uses split Julian dates" do
    sat = F.satellite()
    {:ok, r, v} = S.propagate(sat, 0)
    {:ok, ra, va} = S.propagate_at(sat, ~U[2000-06-27 18:50:19.733568Z])
    assert_vec(r, ra, 1.0e-7)
    assert_vec(v, va, 1.0e-9)
    assert_raise ArgumentError, fn -> S.propagate_at(sat, ~N[2000-06-27 18:50:19]) end
  end

  test "Vallado errors are explicit and do not corrupt the initialized resource" do
    sat = F.satellite("22312")
    before = S.info(sat)
    assert {:ok, _, _} = S.propagate(sat, 0)
    assert {:error, code} = S.propagate(sat, 1440)
    assert code in 1..6
    assert S.info(sat) == before
    assert [{:ok, _, _}, {:error, ^code}, {:ok, _, _}] = S.propagate_many(sat, [0, 1440, 0])
  end

  test "both operation modes and all gravity constants are selectable" do
    for mode <- [:a, :i], grav <- [:wgs72old, :wgs72, :wgs84] do
      sat = F.satellite("00005", opsmode: mode, gravity: grav)
      assert S.info(sat).opsmode == Atom.to_string(mode)
      assert {:ok, _, _} = S.propagate(sat, 0)
    end

    refute S.propagate(F.satellite("00005", gravity: :wgs72), 0) ==
             S.propagate(F.satellite("00005", gravity: :wgs84), 0)
  end

  test "helper input conventions and singularity checks" do
    assert S.mag({3, 4, 0}) == 5.0
    assert S.sgn(-2) == -1.0
    assert S.sgn(0) == 1.0
    {anomaly, mean} = S.newtonnu(0, 1.2)
    assert_in_delta anomaly, 1.2, 1.0e-12
    assert_in_delta mean, 1.2, 1.0e-12
    assert_raise ArgumentError, fn -> S.angle({0, 0, 0}, {1, 0, 0}) end
    assert_raise ArgumentError, fn -> S.rv2coe({1, 0, 0}, {2, 0, 0}, 398_600.8) end
    assert_raise ArgumentError, fn -> S.rv2coe({1, 0, 0}, {0, 1, 0}, -1) end
    assert_raise ArgumentError, fn -> S.newtonnu(1.2, 0.1) end
    assert S.version() =~ "SGP4 Version"
  end

  test "native boundary validates resources, vectors, enums and bounded batches" do
    sat = F.satellite()
    assert_raise ArgumentError, fn -> S.propagate(make_ref(), 0) end
    assert_raise ArgumentError, fn -> Vallado.Native.getgravconst(7) end
    assert_raise ArgumentError, fn -> Vallado.Native.mag({1.0, 2.0}) end

    assert_raise ArgumentError, fn ->
      Vallado.Native.propagate_many(sat, Enum.to_list(1..1025))
    end

    assert_raise ArgumentError, fn -> Vallado.Native.propagate_many(sat, [1.0 | 2.0]) end
    assert_raise ArgumentError, fn -> S.propagate_many(sat, Enum.to_list(1..1025)) end
    assert_raise ArgumentError, fn -> S.propagate(sat, 5_256_001) end
    assert_raise ArgumentError, fn -> S.propagate(sat, "0") end
    assert_raise ArgumentError, fn -> S.mag([1, 2, "3"]) end
    assert_raise ArgumentError, fn -> S.mag([1.0e100, 0, 0]) end
    assert_raise ArgumentError, fn -> S.propagate(sat, Integer.pow(10, 400)) end
  end

  test "invalid calendar inputs fail before native array access" do
    for args <- [
          {2023, 2, 29, 0, 0, 0},
          {2024, 13, 1, 0, 0, 0},
          {2024, 1, 0, 0, 0, 0},
          {2024, 1, 1, 24, 0, 0},
          {2024, 1, 1, 0, 60, 0},
          {2024, 1, 1, 0, 0, 60},
          {2100, 1, 1, 0, 0, 0}
        ] do
      assert_raise ArgumentError, fn -> apply(S, :jday, Tuple.to_list(args)) end
    end

    for day <- [0, -1, 366.0], do: assert_raise(ArgumentError, fn -> S.days2mdhms(2023, day) end)
    assert_raise ArgumentError, fn -> S.invjday(2_451_545, -1) end
  end

  test "TLE validation rejects malformed, mismatched and nonphysical input" do
    {a, b} = F.tle("00005")

    for bad <- [
          "",
          binary_part(a, 0, 68),
          a <> "x",
          F.replace(a, 20, 1, <<0>>),
          F.replace(a, 20, 12, "000.00000000"),
          F.replace(a, 20, 12, "367.00000000"),
          F.replace(a, 44, 1, "x")
        ] do
      assert_raise ArgumentError, fn -> S.from_tle(bad, b, checksum: false) end
    end

    for bad <- [
          F.replace(b, 2, 5, "00006"),
          F.replace(b, 8, 8, "181.0000"),
          F.replace(b, 17, 8, "360.0000"),
          F.replace(b, 52, 11, " 0.00000000"),
          F.replace(b, 8, 8, "1 1.0000")
        ] do
      assert_raise ArgumentError, fn -> S.from_tle(a, bad, checksum: false) end
    end

    assert {:error, 9} = S.from_tle(F.replace(a, 62, 1, "4"), b, checksum: false)

    bad_checksum = F.replace(a, 68, 1, "0")
    assert_raise ArgumentError, fn -> S.from_tle(bad_checksum, b) end
    assert {:ok, _} = S.from_tle(bad_checksum, b, checksum: false)
    assert_raise ArgumentError, fn -> S.from_tle(a, b, gravity: :unknown) end
    assert_raise ArgumentError, fn -> S.from_tle(a, b, opsmode: :manual) end
    assert_raise ArgumentError, fn -> S.from_tle(a, b, misspelled: true) end

    {:ok, alpha5} =
      S.from_tle(
        F.replace(a, 2, 5, "A0005"),
        F.replace(b, 2, 5, "A0005"),
        checksum: false
      )

    assert S.info(alpha5).satnum == "A0005"
    assert S.propagate(alpha5, 0) == S.propagate(F.satellite(), 0)
  end

  defp assert_vec(actual, expected, tolerance) do
    for {a, b} <- Enum.zip(Tuple.to_list(actual), Tuple.to_list(expected)) do
      assert_in_delta a, b, tolerance
    end
  end
end
