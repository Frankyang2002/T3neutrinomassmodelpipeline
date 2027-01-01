"""Fail-closed T3 EFT1 coupling and scalar-basis handoff; no physics aliases inferred."""
from validation.conventions.couplings.portal_normalisation import orthogonal_matrix
from validation.conventions.couplings.portal_normalisation import transport_mass2
from validation.conventions.couplings.portal_normalisation import transport_hhss
from validation.conventions.couplings.portal_normalisation import transport_llss
from validation.conventions.couplings.portal_normalisation import relative_basis_rotation
from validation.conventions.couplings.portal_normalisation import self_bilinear_hessian

__all__ = ['orthogonal_matrix', 'transport_mass2', 'transport_hhss',
           'transport_llss', 'relative_basis_rotation', 'self_bilinear_hessian']
