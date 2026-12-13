# SPDX-FileCopyrightText: Contributors to PyPSA-Eur <https://github.com/pypsa/pypsa-eur>
#
# SPDX-License-Identifier: MIT

import numpy as np
import xarray as xr

from scripts.build_cop_profiles.base_cop_approximator import BaseCopApproximator


class AirConditionerEerApproximator(BaseCopApproximator):
    """
    Approximate the energy efficiency ratio (EER) of air conditioners, i.e. the
    cooling delivered per unit of electricity, as a fraction of the Carnot
    efficiency of a refrigeration cycle.

    The refrigerant evaporates below the indoor temperature and condenses above
    the outdoor temperature. The EER is

        EER = carnot_efficiency * T_evaporator / (T_condenser - T_evaporator)

    with temperatures in Kelvin. The temperature lift is bounded from below by
    ``min_delta_t_lift`` to avoid unrealistically high EER at low outdoor
    temperatures. The EER therefore decreases with rising outdoor temperature,
    which lowers the efficiency at times of peak cooling demand.

    Parameters
    ----------
    indoor_temperature_celsius : float | xr.DataArray | np.ndarray
        Indoor (set-point) temperature in Celsius.
    outdoor_temperature_celsius : float | xr.DataArray | np.ndarray
        Outdoor air temperature in Celsius.
    carnot_efficiency : float, optional
        Ratio of the real to the Carnot EER, by default 0.45.
    delta_t_evaporator : float, optional
        Temperature difference between indoor air and evaporating refrigerant
        in K, by default 14.
    delta_t_condenser : float, optional
        Temperature difference between condensing refrigerant and outdoor air
        in K, by default 15.
    min_delta_t_lift : float, optional
        Minimum temperature lift between evaporator and condenser in K, by
        default 20.
    """

    def __init__(
        self,
        indoor_temperature_celsius: float | xr.DataArray | np.ndarray,
        outdoor_temperature_celsius: float | xr.DataArray | np.ndarray,
        carnot_efficiency: float = 0.45,
        delta_t_evaporator: float = 14.0,
        delta_t_condenser: float = 15.0,
        min_delta_t_lift: float = 20.0,
    ) -> None:
        self.t_evaporator_kelvin = self.celsius_to_kelvin(
            indoor_temperature_celsius - delta_t_evaporator
        )
        self.t_condenser_kelvin = self.celsius_to_kelvin(
            outdoor_temperature_celsius + delta_t_condenser
        )
        self.carnot_efficiency = carnot_efficiency
        self.min_delta_t_lift = min_delta_t_lift

    def _approximate_cop(self) -> xr.DataArray | np.ndarray:
        """
        Approximate the EER of the air conditioner.

        Returns
        -------
        xr.DataArray | np.ndarray
            The EER values.
        """
        delta_t_lift = np.maximum(
            self.t_condenser_kelvin - self.t_evaporator_kelvin,
            self.min_delta_t_lift,
        )
        return self.carnot_efficiency * self.t_evaporator_kelvin / delta_t_lift
