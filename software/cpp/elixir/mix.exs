defmodule Vallado.MixProject do
  use Mix.Project

  def project do
    [
      app: :vallado,
      version: "0.1.0",
      elixir: "~> 1.17",
      compilers: [:elixir_make] ++ Mix.compilers(),
      make_env: fn -> %{"FINE_INCLUDE_DIR" => Fine.include_dir()} end,
      deps: [
        {:fine, "~> 0.1.6", runtime: false},
        {:elixir_make, "~> 0.10.0", runtime: false}
      ]
    ]
  end

  def application, do: []
end
