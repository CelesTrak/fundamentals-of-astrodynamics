require_relative "ValladoMathTimeLib"

module Vallado
  MathTimeLib = ::ValladoMathTimeLib unless const_defined?(:MathTimeLib)
end
