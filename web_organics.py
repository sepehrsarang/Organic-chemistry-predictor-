import streamlit as st

from sm_e_predictor import (
    rx_classif,
    check_nuc,
    base_bulky_classif,
    predict_mechanism,
    TEMP_PROMPT
)

# ==========================================
# PAGE CONFIGURATION
# ==========================================

st.set_page_config(
    page_title="Organic Chemistry Lab",
    page_icon="🧪",
    layout="centered"
)

# ==========================================
# WEBSITE DESIGN
# ==========================================

st.title("🧪 Organic Chemistry Lab")

st.subheader("Reaction Mechanism Predictor")

st.write(
    "Predict the reaction mechanism of an organic "
    "reaction using substrate and nucleophile properties."
)

st.divider()

# ==========================================
# REACTANT INPUTS
# ==========================================

st.header("1. Enter your reactants")

col1, col2 = st.columns(2)

with col1:
    substrate = st.text_input(
        "Substrate (SMILES)",
        placeholder="Example: CCC(C)Br"
    )

with col2:
    nucleophile = st.text_input(
        "Nucleophile (SMILES)",
        placeholder="Example: [OH-]"
    )

st.caption(
    "Remember: The leaving group must be the final "
    "element of the substrate."
)

st.divider()

# ==========================================
# TEMPERATURE INPUT
# ==========================================

st.header("2. Reaction conditions")

temperature = st.text_input(
    "Temperature (°C)",
    placeholder="Optional — enter a number"
)

st.caption(
    "Temperature is only required for certain "
    "weak-base reaction pathways."
)

st.divider()

# ==========================================
# PREDICTION
# ==========================================

if st.button("Predict reaction mechanism", type="primary",
             use_container_width=True):

    if not substrate.strip() or not nucleophile.strip():

        st.warning("Please enter both reactants.")

    else:

        # Substrate classification
        classification = rx_classif(substrate.strip())

        if classification not in [
            "primary", "secondary", "tertiary"
        ]:

            st.error(classification)

        else:

            # Nucleophile classification
            base_class = check_nuc(nucleophile.strip())

            # Base bulkiness
            bulk_class = None

            if base_class == "strong bases, check bulk":

                bulk_class = base_bulky_classif(
                    nucleophile.strip()
                )

            # Mechanism prediction
            result = predict_mechanism(
                substrate.strip(),
                nucleophile.strip(),
                temperature.strip() if temperature.strip()
                else None
            )

            st.divider()
            st.header("3. Prediction results")

            # Substrate information
            st.subheader("Substrate analysis")

            st.success(
                f"RX Classification: {classification.upper()}"
            )

            # Nucleophile information
            st.subheader("Nucleophile analysis")

            st.write(f"Base classification: {base_class}")

            if bulk_class:
                st.write(f"Base bulkiness: {bulk_class}")

            # Final prediction
            st.subheader("Predicted mechanism")

            if result == TEMP_PROMPT:

                st.info(
                    "Temperature is required to distinguish "
                    "between the possible mechanisms. "
                    "Enter the temperature above and predict again."
                )

            elif result.startswith("Invalid temperature"):

                st.error(result)

            elif result.startswith("INVALID"):

                st.error(result)

            elif result == "No reaction – W.B – primary":

                st.warning(result)

            else:

                st.success(result)

st.divider()

# ==========================================
# FOOTER
# ==========================================

st.caption(
    "Organic Chemistry Lab | SN1 • SN2 • E1 • E2"
)

