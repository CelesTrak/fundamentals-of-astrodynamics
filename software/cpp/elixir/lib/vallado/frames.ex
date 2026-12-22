defmodule Vallado.Frames do
  @moduledoc """
  Vallado TEME → Earth-fixed position/velocity (km, km/s), then WGS-84 geodetic
  coordinates. `teme_to_ecef/4` requires explicit EOP: UT1−UTC and TT−UTC in
  seconds, polar motion xp/yp in radians and length-of-day excess in seconds.
  `approximate/3` deliberately uses UT1=UTC, zero polar motion and TT−UTC=69.184s.
  It is a screening approximation, not precision access geometry. Account for
  EOP uncertainty separately; leap seconds are not represented by DateTime.
  """
  def teme_to_ecef(r, v, %DateTime{utc_offset: 0, std_offset: 0} = utc, eop) do
    {jd, fraction} =
      Vallado.SGP4.jday(
        utc.year,
        utc.month,
        utc.day,
        utc.hour,
        utc.minute,
        utc.second + elem(utc.microsecond, 0) / 1_000_000
      )

    jdutc = jd + fraction
    ttt = (jdutc + eop.tt_minus_utc_s / 86400 - 2_451_545) / 36525

    Vallado.Native.teme_ecef(
      float_vector(r),
      float_vector(v),
      {ttt, jdutc + eop.dut1_s / 86400, eop.lod_s / 1, eop.xp_rad / 1, eop.yp_rad / 1}
    )
  end

  def approximate(r, v, utc),
    do:
      teme_to_ecef(r, v, utc, %{tt_minus_utc_s: 69.184, dut1_s: 0, lod_s: 0, xp_rad: 0, yp_rad: 0})

  @doc "Returns %{longitude_deg, latitude_deg, altitude_km} on exact WGS-84."
  def geodetic({x, y, z}) when is_number(x) and is_number(y) and is_number(z) do
    p = :math.sqrt(x * x + y * y)
    if p * p + z * z < 1, do: raise(ArgumentError, "Earth-fixed position too close to origin")
    lon = :math.atan2(y, x)

    lat =
      if p < 1.0e-10,
        do: if(z < 0, do: -:math.pi() / 2, else: :math.pi() / 2),
        else: latitude(p, z, :math.atan2(z, p * (1 - 0.0066943799901413165)), 10)

    n = 6378.137 / :math.sqrt(1 - 0.0066943799901413165 * :math.sin(lat) ** 2)

    height =
      if p < 1.0e-10,
        do: abs(z) - 6356.752314245179,
        else: p / :math.cos(lat) - n

    %{
      longitude_deg: lon * 180 / :math.pi(),
      latitude_deg: lat * 180 / :math.pi(),
      altitude_km: height
    }
  end

  defp latitude(_p, _z, lat, 0), do: lat

  defp latitude(p, z, lat, iterations) do
    n = 6378.137 / :math.sqrt(1 - 0.0066943799901413165 * :math.sin(lat) ** 2)
    latitude(p, z, :math.atan2(z + 0.0066943799901413165 * n * :math.sin(lat), p), iterations - 1)
  end

  defp float_vector({x, y, z}), do: {x / 1, y / 1, z / 1}
end
