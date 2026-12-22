defmodule Vallado.Native do
  @moduledoc false
  @on_load :load_nif

  def load_nif do
    :vallado
    |> :code.priv_dir()
    |> :filename.join(~c"vallado_nif")
    |> :erlang.load_nif(0)
  end

  for {name, arity} <- [
        parse_tle: 5,
        init_gp: 9,
        teme_ecef: 3,
        propagate: 2,
        propagate_many: 2,
        info: 1,
        version: 0,
        getgravconst: 1,
        jday: 6,
        invjday: 2,
        days2mdhms: 2,
        gstime: 1,
        mag: 1,
        dot: 2,
        cross: 2,
        angle: 2,
        rv2coe: 3,
        newtonnu: 2,
        sgn: 1
      ] do
    def unquote(name)(unquote_splicing(Macro.generate_arguments(arity, __MODULE__))) do
      :erlang.nif_error(:nif_not_loaded)
    end
  end
end
