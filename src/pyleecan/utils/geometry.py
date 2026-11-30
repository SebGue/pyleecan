from numpy import sqrt, exp, angle

# Import for Plot debug
# import matplotlib.pyplot as plt
# from ...Functions.Load.import_class import import_class
# from ...definitions import config_dict
# PATCH_COLOR_ALPHA = config_dict["PLOT"]["COLOR_DICT"]["PATCH_COLOR_ALPHA"]


def inter_circle_circle(Zc1, R1, Zc2, R2):
    """INTER_CIRCLE_CIRCLE find the intersection between two circles
    defined by center and radius

    Parameters
    ----------
    Zc1 : complex
        Complex coordinate of the center of the first circle
    R1 : float
        Radius of the first circle
    Zc2 : complex
        Complex coordinate of the center of the second circle
    R2 : float
        Radius of the second circle

    Returns
    -------
    Zlist: list
        List of the complex coordinates of the intersection
    """

    D = abs(Zc1 - Zc2)

    # # Plot for debug
    # Circle = import_class("pyleecan.Classes", "Circle")
    # C1 = Circle(radius=R1, center=Zc1)
    # C2 = Circle(radius=R2, center=Zc2)
    # fig, ax = C1.plot(color=PATCH_COLOR_ALPHA, edgecolor="r")
    # C2.plot(fig=fig, ax=ax, color=PATCH_COLOR_ALPHA, edgecolor="b")
    # ax.plot(0, 0, "kx", zorder=0)
    # ax.plot(Zc1.real, Zc1.imag, "rx", zorder=0)
    # ax.plot(Zc2.real, Zc2.imag, "bx", zorder=0)
    # plt.show()

    # Set the coordinate system center Zc1, Zc2 on Ox+
    Zc1p = 0
    Zc2p = (Zc2 - Zc1) * exp(-1j * angle(Zc2 - Zc1))

    if D > R1 + R2:
        # The two circle are not big enought
        return []
    elif D == (R1 + R2):
        # Only one point between the two circles
        return [(Zc2p - R2) * exp(1j * angle(Zc2 - Zc1)) + Zc1]
    elif R2 > D + R1:
        # Particular cases First circle inside second circle
        return list()
    elif R1 > D + R2:
        # Particular cases Second circle inside first circle
        return list()
    elif R2 == D + R1:
        # Particular cases First circle inside second circle and one intersection
        return [(-R1) * exp(1j * angle(Zc2 - Zc1)) + Zc1]
    elif R1 == D + R2:
        # Particular cases First circle inside second circle and one intersection
        return [(Zc2p + R2) * exp(1j * angle(Zc2 - Zc1)) + Zc1]
    else:  # D < R1 and D < R2:
        # Intersection between the two circles
        # cf https://mathworld.wolfram.com/Circle-CircleIntersection.html
        x = (D**2 - R2**2 + R1**2) / (2 * D)
        y = sqrt(R1**2 - x**2)
        Z1 = (x + 1j * y) * exp(1j * angle(Zc2 - Zc1)) + Zc1
        Z2 = (x - 1j * y) * exp(1j * angle(Zc2 - Zc1)) + Zc1
        return [Z1, Z2]

    # In fact two points formula seems to work in all other cases
    # elif R1 > D:
    #     # Intersections after Zc2p
    #     raise Exception("Not implemented yet")
    # elif R2 > D:
    #     # Intersections beforz Zc1p
    #     raise Exception("Not implemented yet")
    # else:
    #     raise Exception("Case should not happend")
from numpy import sqrt


def circle_from_3_points(Z1, Z2, Z3):
    """Return the center and radius of a circle defined by 3 points

    Parameters:
    -----------
    Z1 : complex
        First point coordinates
    Z2 : complex
        Second point coordinates
    Z3 : complex
        Third point coordinates

    Returns:
    --------
    R : float
        Radius of the circle [m]
    Zc : complex
        Coordinate of the circle center
    """

    if Z1.imag == Z2.imag and Z1.imag == Z3.imag:
        raise Exception("Error: The 3 points are aligned !")
    if Z1.real == Z2.real and Z1.real == Z3.real:
        raise Exception("Error: The 3 points are aligned !")

    # Avoid div by 0
    if Z3.imag == Z1.imag:
        # Change Z1 and Z2
        tmp = Z2
        Z2 = Z1
        Z1 = tmp

    X1 = Z1.real
    Y1 = Z1.imag

    X2 = Z2.real
    Y2 = Z2.imag

    X3 = Z3.real
    Y3 = Z3.imag

    # All three points are on the circle :
    # (X1-Xc)² + (Y1-Yc)² - R² =0  (Eq1)
    # (X2-Xc)² + (Y2-Yc)² - R² =0  (Eq2)
    # (X3-Xc)² + (Y3-Yc)² - R² =0  (Eq3)

    # (Eq1-Eq2)
    # (X1² -2*X1*Xc + Xc² + Y1² -2*Y1*Yc + Yc² - R²) - (X2² -2*X2*Xc + Xc² + Y2² -2*Y2*Yc + Yc² - R²) = 0
    # X1² - X2² + 2*(X2-X1)*Xc + Y1² - Y2² + 2*(Y2-Y1)*Yc = 0

    # (Eq1-Eq3)
    # X1² - X3² + 2*(X3-X1)*Xc + Y1² - Y3² + 2*(Y3-Y1)*Yc = 0
    # Yc = (-X1² + X3² - 2*(X3-X1)*Xc - Y1² + Y3²)/2*(Y3-Y1)

    # Yc into (Eq1-Eq2)
    # X1² - X2² + 2*(X2-X1)*Xc + Y1² - Y2² + 2*(Y2-Y1)*(-X1² + X3² - 2*(X3-X1)*Xc - Y1² + Y3²)/2*(Y3-Y1)= 0
    # A = (Y2-Y1)/(Y3-Y1)
    # -X1² + X2² - Y1² + Y2² = 2*(X2-X1)*Xc  + A(-X1² + X3² - 2*(X3-X1)*Xc - Y1² + Y3²)
    # -X1² + X2² - Y1² + Y2² + A(X1² -X3² +Y1² -Y3²) = 2*(X2-X1)*Xc - 2*A*(X3-X1)*Xc
    A = (Y2 - Y1) / (Y3 - Y1)
    Xc = (
        -(X1**2) + X2**2 - Y1**2 + Y2**2 + A * (X1**2 - X3**2 + Y1**2 - Y3**2)
    ) / (2 * (X2 - X1) - 2 * A * (X3 - X1))

    # Eq1-Eq3
    Yc = (-(X1**2) + X3**2 - 2 * (X3 - X1) * Xc - Y1**2 + Y3**2) / (2 * (Y3 - Y1))

    # Eq1
    R = sqrt((X1 - Xc) ** 2 + (Y1 - Yc) ** 2)

    return (R, Xc + 1j * Yc)
