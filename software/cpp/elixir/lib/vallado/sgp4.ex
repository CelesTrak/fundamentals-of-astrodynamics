defmodule Vallado.SGP4 do
  @moduledoc """
  Fine bindings to the Vallado `SGP4/SGP4/SGP4.cpp` implementation.

  States are **TEME**, with position in km and velocity in km/s. Propagation
  takes minutes since the TLE epoch, not Unix time. Resources are immutable:
  each call copies the initialized native record before running SGP4.

  WGS-72 and AFSPC mode are defaults.
  Malformed input raises `ArgumentError`; orbital failures return
  `{:error, code}`. Code -1 means a nonfinite native result, positive codes
  are Vallado SGP4 errors.
  """
  alias Vallado.Native

  @opaque satellite :: reference()
  @type vector3 :: {float(), float(), float()}
  @type state_result :: {:ok, vector3(), vector3()} | {:error, integer()}

  @doc "Gravity enum values used by Vallado."
  def gravity_models, do: %{wgs72old: 0, wgs72: 1, wgs84: 2}

  @doc "The upstream version string (not a wrapper or data-accuracy version)."
  defdelegate version(), to: Native

  @doc """
  Parses two 69-byte TLE lines and initializes an opaque satellite resource.

  Options: `gravity: :wgs72 | :wgs72old | :wgs84`,
  `opsmode: :a | :i`, `checksum: true | false`. Defaults are `:wgs72`, `:a`,
  and `true`. Trim file line endings before calling; verification-file time
  suffixes are not TLE content and must be removed explicitly.
  """
  @spec from_tle(String.t(), String.t(), keyword()) :: {:ok, satellite()} | {:error, integer()}
  def from_tle(line1, line2, opts \\ []) do
    opts = Keyword.validate!(opts, gravity: :wgs72, opsmode: :a, checksum: true)

    mode =
      case opts[:opsmode] do
        :a -> "a"
        :i -> "i"
        _ -> raise ArgumentError, "opsmode must be :a or :i"
      end

    Native.parse_tle(line1, line2, model!(opts[:gravity]), mode, opts[:checksum])
  end

  @doc "Returns a snapshot of initialization metadata; propagation never changes it."
  def info(sat) do
    {id, error, jd, fraction, e, i, node, argp, m, n, bstar, method, mode} = Native.info(sat)

    %{
      satnum: id,
      error: error,
      epoch_jd: jd,
      epoch_fraction: fraction,
      eccentricity: e,
      inclination_rad: i,
      raan_rad: node,
      argument_of_perigee_rad: argp,
      mean_anomaly_rad: m,
      mean_motion_rad_min: n,
      bstar: bstar,
      method: method,
      opsmode: mode
    }
  end

  @doc "TEME state at minutes since epoch; absolute time limit is 5,256,000 minutes."
  @spec propagate(satellite(), number()) :: state_result()
  def propagate(sat, minutes), do: Native.propagate(sat, number!(minutes))

  @doc "Up to 1024 times in input order, with a separate success/error result for each."
  @spec propagate_many(satellite(), [number()]) :: [state_result()]
  def propagate_many(sat, times) when is_list(times) do
    if length(times) > 1024, do: raise(ArgumentError, "at most 1024 times per native batch")
    Native.propagate_many(sat, Enum.map(times, &number!/1))
  end

  def propagate_many(_, _), do: raise(ArgumentError, "times must be a proper list")

  @doc """
  Propagates at a UTC DateTime, preserving split Julian-date arithmetic.
  Leap-second labels are unsupported. This is the conventional TLE time
  interpretation, not a UT1/EOP or Earth-fixed frame transformation.
  """
  @spec propagate_at(satellite(), DateTime.t()) :: state_result()
  def propagate_at(sat, %DateTime{utc_offset: 0, std_offset: 0, calendar: Calendar.ISO} = dt) do
    {us, _precision} = dt.microsecond
    {jd, frac} = jday(dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second + us / 1.0e6)
    %{epoch_jd: epoch, epoch_fraction: epoch_frac} = info(sat)
    propagate(sat, (jd - epoch + (frac - epoch_frac)) * 1440.0)
  end

  def propagate_at(_, _), do: raise(ArgumentError, "expected an ISO UTC DateTime")

  @doc "Returns {tumin, mu, radius_km, xke, j2, j3, j4, j3_over_j2}."
  def getgravconst(model \\ :wgs72), do: Native.getgravconst(model!(model))

  @doc "Calendar to {Julian day, fraction}; years 1901..2099, seconds in [0,60)."
  def jday(y, m, d, h, min, sec), do: Native.jday(y, m, d, h, min, number!(sec))
  @doc "Split Julian date to {year, month, day, hour, minute, second}."
  def invjday(jd, frac), do: Native.invjday(number!(jd), number!(frac))
  @doc "Day of year (1-based, with fraction) to {month, day, hour, minute, second}."
  def days2mdhms(y, days), do: Native.days2mdhms(y, number!(days))
  @doc "Greenwich sidereal angle in radians; the input Julian date is UT1."
  def gstime(jdut1), do: Native.gstime(number!(jdut1))
  @doc "Euclidean magnitude of a three-element list or tuple."
  def mag(v), do: Native.mag(vector!(v))
  @doc "Dot product of two three-element vectors."
  def dot(a, b), do: Native.dot(vector!(a), vector!(b))
  @doc "Cross product, returned as a tuple."
  def cross(a, b), do: Native.cross(vector!(a), vector!(b))
  @doc "Angle in radians between nonzero vectors."
  def angle(a, b), do: Native.angle(vector!(a), vector!(b))

  @doc """
  State to osculating elements: {p, a, e, i, raan, argp, nu, m, u, lon, peri}.
  Distances are km, angles radians, mu km^3/s^2. Vallado's undefined-angle
  sentinel (999999.1) is preserved for singular orbital elements.
  These osculating elements are not TLE mean elements.
  """
  def rv2coe(r, v, mu), do: Native.rv2coe(vector!(r), vector!(v), number!(mu))
  @doc "Elliptic true anomaly to {eccentric anomaly, mean anomaly}, in radians."
  def newtonnu(e, nu), do: Native.newtonnu(number!(e), number!(nu))
  @doc "Vallado sign helper; zero returns +1.0."
  def sgn(x), do: Native.sgn(number!(x))

  defp model!(name) do
    case Map.fetch(gravity_models(), name) do
      {:ok, value} -> value
      :error -> raise ArgumentError, "unknown gravity model #{inspect(name)}"
    end
  end

  defp vector!([a, b, c]), do: {number!(a), number!(b), number!(c)}
  defp vector!({a, b, c}), do: {number!(a), number!(b), number!(c)}
  defp vector!(_), do: raise(ArgumentError, "expected a three-element numeric vector")

  defp number!(x) when is_number(x) do
    x / 1
  rescue
    ArithmeticError -> raise ArgumentError, "number exceeds floating-point range"
  end

  defp number!(_), do: raise(ArgumentError, "expected a number")
end
