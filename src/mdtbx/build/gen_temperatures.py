import argparse
import math
from functools import partial

from scipy.special import erfcx

from ..logger import generate_logger

LOGGER = generate_logger(__name__)

# ref: https://virtualchemistry.org/remd-temperature-generator/
# ref: https://github.com/dspoel/remd-temperature-generator

# Constants
A0 = -59.2194
A1 = 0.07594
B0 = -22.8396
B1 = 0.01347
D0 = 1.1677
D1 = 0.002976
KB = 0.008314  # kJ/mol/K
MAXITER = 100


def add_subcmd(subparsers):
    parser = subparsers.add_parser(
        "gen_temperatures",
        help="Generate temperatures for REMD simulations",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--pdes", type=float, required=True, help="Exchange probability"
    )
    parser.add_argument(
        "--tlow", type=float, required=True, help="Lower temperature limit"
    )
    parser.add_argument(
        "--thigh", type=float, required=True, help="Upper temperature limit"
    )
    parser.add_argument(
        "--nw", type=int, required=True, help="Number of water molecules"
    )
    parser.add_argument("--np", type=int, required=True, help="Number of protein atoms")
    parser.add_argument("--tol", type=float, default=1e-4, help="Tolerance")

    parser.add_argument(
        "--pc",
        type=int,
        default=0,
        choices=[0, 1, 2],
        help="Constraints in the protein: 0=Fully Flexible, 1=Bonds to hydrogens only, 2=All bonds",
    )

    parser.add_argument(
        "--wc",
        type=int,
        default=0,
        choices=[0, 2, 3],
        help="Constraints in water: 0=Fully Flexible, 2=Flexible angle, 3=Rigid",
    )

    parser.add_argument(
        "--hff",
        type=int,
        default=0,
        choices=[0, 1],
        help="Hydrogens in protein: 0=All H, 1=Polar H",
    )

    parser.add_argument(
        "--vs",
        type=int,
        default=0,
        choices=[0, 1],
        help="Virtual sites in protein: 0=None, 1=Virtual Hydrogen",
    )

    parser.add_argument(
        "--alg",
        type=int,
        default=0,
        choices=[0, 1],
        help="Simulation type: 0=NPT, 1=NVT (Note: only NPT is fully supported)",
    )

    parser.set_defaults(func=run)


def calc_mu(nw, n_prot_atoms, temp, fener):
    return (A0 + A1 * temp) * nw + (B0 + B1 * temp) * n_prot_atoms - temp * fener


def exchange_statistics(t1, t2, *, nw, nprot, ndf, flex_ener):
    """Return mu12, sigma12, and the exchange probability of two temperatures."""
    mu12 = (t2 - t1) * ((A1 * nw) + (B1 * nprot) - flex_ener)
    sig12 = math.sqrt(
        ndf * (D1 * D1 * (t1 * t1 + t2 * t2) + 2 * D1 * D0 * (t1 + t2) + 2 * D0 * D0)
    )
    beta_difference = (1.0 / KB) * ((1.0 / t1) - (1.0 / t2))
    never_rejected = 0.5 * math.erfc(mu12 / (sig12 * math.sqrt(2)))
    # Closed form of the integral of Gaussian(u) exp(-beta_difference u) for u > 0.
    argument = (beta_difference * sig12**2 - mu12) / (sig12 * math.sqrt(2))
    if argument > 0:
        accepted = 0.5 * math.exp(-(mu12**2) / (2 * sig12**2)) * float(erfcx(argument))
    else:
        accepted = (
            0.5
            * math.exp(beta_difference**2 * sig12**2 / 2 - beta_difference * mu12)
            * math.erfc(argument)
        )
    return mu12, sig12, never_rejected + accepted


def next_temperature(t1, thigh, pdes, tol, statistics):
    """Find the temperature that exchanges with t1 at the requested probability."""
    if statistics(t1, thigh)[2] >= pdes - tol:
        return thigh
    low, high = t1, thigh
    for _ in range(MAXITER):
        t2 = (low + high) / 2.0
        probability = statistics(t1, t2)[2]
        if abs(probability - pdes) <= tol:
            return t2
        if probability > pdes:
            low = t2
        else:
            high = t2
    raise RuntimeError(f"No temperature after {t1:.2f} K reaches Pdes within {tol}")


def _print_summary(args, npp, nh, nc, vc, ndf, flex_ener):
    print("Summary of input and derived variables:")
    print(f"Pdes: {args.pdes}")
    print(f"Temperature range: {args.tlow} - {args.thigh}")
    print(f"Number of water molecules: {args.nw}")
    print(f"Number of protein atoms: {args.np}")
    if npp > 0:
        print(f"Including all H: ~ {npp}")
    print(f"Number of hydrogens in protein: ~ {nh}")
    print(f"Number of constraints: ~ {nc}")
    print(f"Number of vsites: ~ {vc}")
    print(f"Number of degrees of freedom: ~ {ndf}")
    print(f"Energy loss due to constraints: {flex_ener:.2f} (kJ/mol K)")
    print("-" * 40)


def _print_table(args, t_list, mu_list, sigma_list, mm_list, ss_list, p_list):
    # The last interval is forced to end at thigh, so its exchange probability
    # is fixed by the temperature range rather than by pdes. Flag it when it
    # deviates from the requested pdes so the deviation is not silently hidden.
    last_clamped = (
        len(p_list) > 0
        and t_list[-1] == args.thigh
        and abs(p_list[-1] - args.pdes) > args.tol
    )

    print("\nTemperatures and Energies")
    print(
        f"{'Index':<5} {'Temp (K)':<10} {'mu':<10} {'sigma':<10} {'mu12':<10} {'sigma12':<10} {'P12':<10}"
    )

    for k in range(len(t_list)):
        idx = k + 1
        temp = t_list[k]
        mu = mu_list[k]
        sigma = sigma_list[k]

        if k == 0:
            print(f"{idx:<5} {temp:<10.2f} {mu:<10.0f} {sigma:<10.2f}")
        else:
            # Previous interval values
            prev_mu12 = mm_list[k - 1]
            prev_sig12 = ss_list[k - 1]
            prev_p = p_list[k - 1]
            mark = "*" if (last_clamped and k == len(t_list) - 1) else ""
            print(
                f"{idx:<5} {temp:<10.2f} {mu:<10.0f} {sigma:<10.2f} {prev_mu12:<10.1f} {prev_sig12:<10.2f} {prev_p:<10.4f}{mark}"
            )

    if last_clamped:
        print(
            "* Last interval ends at thigh; its exchange probability "
            f"({p_list[-1]:.4f}) is fixed by the temperature range, not pdes ({args.pdes})."
        )
        LOGGER.info(
            "Last interval clamped to thigh=%s; P12=%.4f deviates from pdes=%s",
            args.thigh,
            p_list[-1],
            args.pdes,
        )

    print("\nTemperature list for scripting:")
    print(", ".join([f"{t:.2f}" for t in t_list]))


def run(args):
    # Input validation
    if not (0 < args.pdes < 1):
        raise ValueError(
            "Exchange probability Pdes must be greater than 0 and less than 1"
        )
    if args.thigh <= args.tlow:
        raise ValueError("Upper temperature limit must be greater than lower limit")
    if args.tlow <= 0 or args.thigh <= 0:
        raise ValueError("Temperatures must be > 0")
    if args.np <= 0:
        raise ValueError("Number of protein atoms must be positive")
    if args.nw < 0:
        raise ValueError("Number of water molecules cannot be negative")
    if args.tol <= 0:
        raise ValueError("Tolerance must be positive")
    if args.alg != 0:
        raise ValueError("Can not do constant volume yet!")

    # Calculate derived variables
    npp = 0
    nprot = 0
    nh = 0
    vc = 0
    nc = 0

    if args.hff == 0:
        nh = round(args.np * 0.5134)
        if args.vs == 1:
            vc = round(1.91 * nh)
        nprot = args.np
    else:
        npp = round(args.np / 0.65957)
        nh = round(args.np * 0.22)
        if args.vs == 1:
            vc = round(args.np + 1.91 * nh)
        nprot = npp

    if args.pc == 1:
        nc = nh
    elif args.pc == 2:
        nc = args.np

    ndf = (9 - args.wc) * args.nw + 3 * args.np - nc - vc
    flex_ener = 0.5 * KB * (nc + vc + args.wc * args.nw)

    _print_summary(args, npp, nh, nc, vc, ndf, flex_ener)

    # Main loop
    t_list = [args.tlow]
    p_list = []
    mu_list = []
    sigma_list = []
    mm_list = []
    ss_list = []

    # Initial values for T1 (first temperature)
    mu_list.append(calc_mu(args.nw, nprot, args.tlow, flex_ener))
    sigma_list.append(math.sqrt(ndf) * (D0 + D1 * args.tlow))

    statistics = partial(
        exchange_statistics, nw=args.nw, nprot=nprot, ndf=ndf, flex_ener=flex_ener
    )
    while t_list[-1] < args.thigh:
        t1 = t_list[-1]
        t2 = next_temperature(t1, args.thigh, args.pdes, args.tol, statistics)
        mu12, sig12, probability = statistics(t1, t2)
        p_list.append(probability)
        mm_list.append(mu12)
        ss_list.append(sig12)
        t_list.append(t2)
        mu_list.append(calc_mu(args.nw, nprot, t2, flex_ener))
        sigma_list.append(math.sqrt(ndf) * (D0 + D1 * t2))

    _print_table(args, t_list, mu_list, sigma_list, mm_list, ss_list, p_list)
    return {"temperatures_k": t_list, "exchange_probabilities": p_list}
