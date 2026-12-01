# ==========================================
# 0. INPUT CONVENTIONS (to be shown to the user)
# ==========================================
# Substrate (SMILES, leaving group written LAST, as part of the main chain):
#   - The leaving group (F, Cl, Br, I) must be the final element.
#   - It must never appear inside parentheses (e.g. CC(Br)C is rejected).
#   - The carbon bonded to it is the last Chain-C (depth 0) before it.
#     Branches go in parentheses:  CC(C)Br, CC(C)(C)Br, CC(CC)Br
#   - Parentheses must be correctly opened and closed.
#   - The pivotal carbon must have 1, 2 or 3 carbon connections
#     (methyl halides and 4+ connections are rejected).


# ==========================================
# 1. SUBSTRATE VALIDATION + CLASSIFICATION
# ==========================================

LEAVING_GROUPS = ["F", "Cl", "Br", "I"]


def validate_substrate(substrate):
    '''Return an error message if the input breaks the conventions, else None'''

    # Leaving group must be the final element
    leaving_group = None
    for group in LEAVING_GROUPS:
        if substrate.endswith(group):
            leaving_group = group
            break

    if leaving_group is None:
        return "There is no good leaving group"

    body = substrate[:-len(leaving_group)]

    # Leaving group must appear only once (never in parentheses / mid-chain)
    if any(group in body for group in LEAVING_GROUPS):
        return "Leaving group must appear once, as the final element"

    # Parentheses must be correctly opened and closed
    depth = 0
    for ch in body:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if depth < 0:
            return "Parentheses incorrectly opened/closed"

    if depth != 0:
        return "Parentheses incorrectly opened/closed"

    # The carbon before the leaving group must be a Chain-C
    if not body or body[-1] not in "C)":
        return "Carbon before leaving group must be a Chain-C"

    return None


def rx_classif(substrate):
    '''Return primary, secondary, tertiary, or an error message'''

    # 0. Validate the input conventions
    error = validate_substrate(substrate)
    if error:
        return error

    # 1. Remove the leaving group
    for group in LEAVING_GROUPS:
        if substrate.endswith(group):
            substrate = substrate[:-len(group)]
            break

    # 2. Find the pivotal carbon (reverse search)
    depth = 0
    pivotal_index = None

    for i in range(len(substrate) - 1, -1, -1):

        if substrate[i] == ")":
            depth += 1

        elif substrate[i] == "(":
            depth -= 1

        elif substrate[i] == "C" and depth == 0:
            pivotal_index = i
            break

    if pivotal_index is None:
        return "pivotal carbon convention not respected"

    # 3. Count connections to the pivotal carbon
    connections = 0

    # Left neighbouring Chain-C
    if pivotal_index > 0:
        connections += 1

    # Count direct branch-Cs (only the first C of each branch)
    depth = 0
    branch_counted = False

    for i in range(pivotal_index + 1, len(substrate)):

        if substrate[i] == "(":

            if depth == 0:
                branch_counted = False

            depth += 1

        elif substrate[i] == ")":
            depth -= 1

        elif substrate[i] == "C" and depth == 1 and not branch_counted:
            connections += 1
            branch_counted = True

    # 4. Determine RX classification
    if connections == 1:
        return "primary"

    elif connections == 2:
        return "secondary"

    elif connections == 3:
        return "tertiary"

    else:
        return "invalid substrate"


# ==========================================
# 2. NUCLEOPHILE CLASSIFICATION LISTS
# ==========================================


# WEAK BASE + GOOD NUCLEOPHILE LIST

weakbase_goodNu = [

    # Oxygen nucleophiles
    "CC(=O)[O-]",                 # Acetate
    "O=C[O-]",                    # Formate
    "O=C([O-])c1ccccc1",          # Benzoate
    "[O-][N+]([O-])=O",           # Nitrate
    "[O-]N=O",                    # Nitrite
    "[O-]S(=O)(=O)[O-]",          # Sulfate
    "[O-]S(=O)(=O)O",             # Bisulfate
    "O=C([O-])C(F)(F)F",          # Trifluoroacetate
    "[O-]c1ccccc1",               # Phenoxide

    # Nitrogen nucleophiles
    "[N-]=[N+]=[N-]",             # Azide
    "[NH-]C#N",                   # Cyanamide anion
    "[N-](C(=O)C)C(=O)C",         # Imide anion
    "[N-](S(=O)(=O)C)S(=O)(=O)C", # Sulfonamide anion

    # Carbon nucleophiles
    "[CH-](C(=O)[O-])C(=O)[O-]",  # Malonate
    "[CH-](C(=O)C)C(=O)[O-]",     # Acetoacetate
    "[C-](C)(C)[N+](=O)[O-]",     # Nitroalkane anion
    "[C-]#N",                     # Cyanide
    "[C-](c1ccccc1)(c1ccccc1)c1ccccc1", # Triphenylmethyl anion

    # Halide nucleophiles
    "[I-]",                       # Iodide
    "[Br-]",                      # Bromide
    "[Cl-]",                      # Chloride

    # Sulfur nucleophiles
    "[SH-]",                      # Hydrosulfide
    "[S-]C",                      # Methylthiolate
    "[S-]CC",                     # Ethylthiolate
    "[S-]c1ccccc1",               # Thiophenolate
    "[S-]C#N",                    # Thiocyanate
    "[O-]S(=O)(=O)[S-]"           # Thiosulfate
]


# ==========================================
# 3. STRONG NON-BULKY BASE EXCEPTIONS
# ==========================================

exc_strong = [
    "[PH2-]",
    "[H-]",          # Hydride (NaH, KH)
    "C[Mg]Br",
    "CC[Mg]Br",
    "CCCC[Mg]Br",
    "C[Li]",
    "CC[Li]",
    "CCCC[Li]"
]


# ==========================================
# 4. MAIN NUCLEOPHILE CLASSIFICATION
# ==========================================

def check_nuc(nucleophile):

    patterns = [
        "[O-]",
        "[N-]",
        "[C-]",
        "[OH-]",
        "[NH-]",
        "[CH3O-]",
        "[CH2-]C",
        "[NH2-]",
        "[I-]",
        "[Br-]",
        "[Cl-]",
        "[SH-]",
        "[S-]"
    ]

    # PATHWAY 1: Weak bases with good nucleophilicity

    if any(item in nucleophile for item in weakbase_goodNu):
        return "weak bases including good NU"

    # PATHWAY 2: Strong non-bulky exceptions

    elif nucleophile in exc_strong:
        return "strong non bulky"

    # PATHWAY 3: Remaining strong-base patterns

    elif any(pattern in nucleophile for pattern in patterns):
        return "strong bases, check bulk"

    # PATHWAY 4: Remaining nucleophiles

    else:
        return "weak base poor NU"


# ==========================================
# 5. BASE BULKINESS CLASSIFICATION
# ==========================================

def base_bulky_classif(nucleophile):
    """
    Determines whether a strong base is bulky or non-bulky.

    Returns:
        BULKY
        NON_BULKY
        INVALID
        NO_MATCHING_BASE_PATTERN
    """

    # 0. Bases with no carbon skeleton ([OH-], [NH2-], ...) are non-bulky

    if "C" not in nucleophile.replace("Cl", ""):
        return "NON_BULKY"

    # 1. Find the basic atom by scanning backwards

    basic_atom_index = None

    for i in range(len(nucleophile) - 1, 0, -1):

        if nucleophile[i] == "]" and nucleophile[i - 1] == "-":
            basic_atom_index = i
            break

    if basic_atom_index is None:
        return "NO_MATCHING_BASE_PATTERN"

    # 2. Find the opening bracket of the identified basic atom

    opening_bracket = nucleophile.rfind(
        "[", 0, basic_atom_index + 1
    )

    if opening_bracket == -1:
        return "INVALID: Incorrect brackets"

    # 3. Extract the carbon skeleton

    if opening_bracket == 0:

        substrate = nucleophile[basic_atom_index + 1:]
        prefix_base = True

    else:

        substrate = nucleophile[0:opening_bracket]
        prefix_base = False

    # 4. Find the pivotal carbon

    depth = 0
    pivotal_index = None

    if prefix_base:

        for i in range(len(substrate)):

            if substrate[i] == "(":
                depth += 1

            elif substrate[i] == ")":
                depth -= 1

            elif substrate[i] == "C" and depth == 0:
                pivotal_index = i
                break

    else:

        for i in range(len(substrate) - 1, -1, -1):

            if substrate[i] == ")":
                depth += 1

            elif substrate[i] == "(":
                depth -= 1

            elif substrate[i] == "C" and depth == 0:
                pivotal_index = i
                break

    # 5. Validate pivotal carbon

    if pivotal_index is None:
        return "INVALID: Input does not respect SMILES conventions"

    # 6. Count carbon connections

    if prefix_base:

        connections = 0
        depth = 0
        branch_counted = False

        for i in range(pivotal_index + 1, len(substrate)):

            if substrate[i] == "(":

                if depth == 0:
                    branch_counted = False

                depth += 1

            elif substrate[i] == ")":
                depth -= 1

            elif substrate[i] == "C":

                if depth == 0:
                    connections += 1
                    break

                elif depth == 1 and not branch_counted:
                    connections += 1
                    branch_counted = True

    else:

        if pivotal_index == 0:
            return "NON_BULKY"

        connections = 1
        depth = 0
        branch_counted = False

        for i in range(pivotal_index + 1, len(substrate)):

            if substrate[i] == "(":

                if depth == 0:
                    branch_counted = False

                depth += 1

            elif substrate[i] == ")":
                depth -= 1

            elif substrate[i] == "C":

                if depth == 0:
                    break

                elif depth == 1 and not branch_counted:
                    connections += 1
                    branch_counted = True

    # 7. Determine bulkiness

    if connections == 3:
        return "BULKY"

    return "NON_BULKY"


# ==========================================
# 6. FINAL MECHANISM PREDICTION
# ==========================================

TEMP_PROMPT = "What is the temperature? (Number only in Celsius)"


def predict_mechanism(substrate, nucleophile, temperature=None):

    # 1. Classify the substrate

    rx_class = rx_classif(substrate)

    if rx_class not in ["primary", "secondary", "tertiary"]:
        return rx_class

    # 2. Classify the nucleophile/base

    base_class = check_nuc(nucleophile)

    # 3. Strong base: check bulkiness

    if base_class == "strong bases, check bulk":

        bulk_class = base_bulky_classif(nucleophile)

        if bulk_class == "BULKY":
            return "E2 – bulky strong base"

        elif bulk_class == "NON_BULKY":
            base_class = "strong non bulky"

        else:
            return bulk_class

    # 4. Strong non-bulky base

    if base_class == "strong non bulky":

        if rx_class == "primary":
            return "SN2 – strong non bulky – primary"

        else:
            return "E2 – strong non bulky – secondary or tertiary"

    # 5. Weak base, good nucleophile

    elif base_class == "weak bases including good NU":

        if rx_class in ["primary", "secondary"]:
            return "SN2 – poor base, good NU – primary or secondary"

        else:

            # Temperature required for tertiary substrates

            if temperature is None:
                return TEMP_PROMPT

            try:
                temperature = float(temperature)

            except (ValueError, TypeError):
                return "Invalid temperature. Please enter a number in Celsius."

            if temperature > 50:
                return "E1 – P.B + tertiary – high T"
            else:
                return "SN1 – P.B + tertiary – low T"

    # 6. Weak base, poor nucleophile

    elif base_class == "weak base poor NU":

        if rx_class == "primary":
            return "No reaction – W.B – primary"

        else:

            # Temperature required for secondary and tertiary substrates

            if temperature is None:
                return TEMP_PROMPT

            try:
                temperature = float(temperature)

            except (ValueError, TypeError):
                return "Invalid temperature. Please enter a number in Celsius."

            if temperature > 50:
                return "E1 – W.B + P.N – high T"
            else:
                return "SN1 – W.B + P.N – low T"

    # 7. Unexpected classification

    else:
        return "Unable to determine reaction mechanism"


# ==========================================
# 7. PROGRAM EXECUTION
# ==========================================

if __name__ == "__main__":

    substrate = input("Enter the substrate: ")
    nucleophile = input("Enter the nucleophile: ")

    result = predict_mechanism(substrate, nucleophile)

    if result == TEMP_PROMPT:

        temperature = input(result + " ")

        result = predict_mechanism(
            substrate,
            nucleophile,
            temperature
        )

    print("\nPredicted result:", result)
