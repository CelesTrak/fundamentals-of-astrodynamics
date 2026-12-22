defmodule Vallado.GP do
  @moduledoc """
  Initialize WGS-72/AFSPC SGP4 from GP mean elements. Angles are degrees,
  mean motion revolutions/day, BSTAR inverse Earth radii, epoch a UTC DateTime.
  These must be SGP4 mean elements, never osculating Kepler elements.
  SGP4 does not use the supplied TLE mean-motion derivatives; they are zero here.
  Catalog identity stays with the caller (the native record uses `00000`).
  """
  def from_elements(%{epoch: %DateTime{utc_offset: 0, std_offset: 0} = epoch} = gp) do
    {jd, fraction} =
      Vallado.SGP4.jday(
        epoch.year,
        epoch.month,
        epoch.day,
        epoch.hour,
        epoch.minute,
        epoch.second + elem(epoch.microsecond, 0) / 1_000_000
      )

    rad = :math.pi() / 180

    Vallado.Native.init_gp(
      jd,
      fraction,
      gp.eccentricity / 1,
      gp.inclination_deg * rad,
      gp.raan_deg * rad,
      gp.arg_pericenter_deg * rad,
      gp.mean_anomaly_deg * rad,
      gp.mean_motion_rev_d * 2 * :math.pi() / 1440,
      gp.bstar / 1
    )
  end
end
