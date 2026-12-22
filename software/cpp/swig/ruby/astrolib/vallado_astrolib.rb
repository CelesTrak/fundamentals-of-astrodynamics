require_relative "ValladoAstroLib"

module Vallado
  AstroLib = ::ValladoAstroLib unless const_defined?(:AstroLib)
end
