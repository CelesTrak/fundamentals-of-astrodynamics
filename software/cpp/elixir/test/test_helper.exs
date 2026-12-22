ExUnit.start()

defmodule Vallado.TestFixtures do
  # These are the same checked-in inputs and TEME verification outputs used by
  # Vallado's own driver. No computed wrapper output is used as a golden value.
  @root Path.expand("../../TestSGP4/TestSGP4", __DIR__)

  def tle(id) do
    lines =
      File.read!(Path.expand("../../../../datalib/SGP4-VER.TLE", __DIR__))
      |> String.split(~r/\r?\n/)

    index = Enum.find_index(lines, &String.starts_with?(&1, "1 #{id}"))
    {Enum.at(lines, index), Enum.at(lines, index + 1) |> binary_part(0, 69)}
  end

  def satellite(id \\ "00005", opts \\ []) do
    {one, two} = tle(id)
    {:ok, sat} = Vallado.SGP4.from_tle(one, two, opts)
    sat
  end

  def published_states(id) do
    File.read!(Path.join(@root, "#{id}.e"))
    |> String.split(~r/\r?\n/)
    |> Enum.filter(&Regex.match?(~r/^\s*-?\d+\.\d+\s/, &1))
    |> Enum.map(fn line ->
      [seconds, x, y, z, vx, vy, vz] = line |> String.split() |> Enum.map(&String.to_float/1)
      {seconds / 60, {x, y, z}, {vx, vy, vz}}
    end)
  end

  def replace(line, offset, size, replacement) when byte_size(replacement) == size do
    binary_part(line, 0, offset) <>
      replacement <>
      binary_part(line, offset + size, byte_size(line) - offset - size)
  end
end
