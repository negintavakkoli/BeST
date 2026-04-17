import streamlit as st
import pandas as pd
import json
import subprocess

st.title("🔄 Simulation Setup")

# Session state to store saved data in memory
if "saved_data" not in st.session_state:
    st.session_state.saved_data = []

with st.form("simulation_form"):
    # Inputs
    text_input = st.text_input("Name")
    time_step = st.number_input("Time step", min_value=0, value=10)
    initial_range = st.number_input("Initial range number", min_value=0, value=10, step=1)

    # Submit button for the form
    submitted = st.form_submit_button("Save Settings")

    if submitted:
        # Create the dictionary entry
        entry = {
            "Name of Simulation": text_input,
            "Time step": time_step,
            "Initial number Range": initial_range
        }
        
        # 1. Update session state for the UI table
        st.session_state.saved_data.append(entry)
        
        # 2. Save to setting.json file locally
        try:
            with open("setting.json", "w") as f:
                json.dump(entry, f, indent=4)
            st.success("Settings saved to setting.json!")
        except Exception as e:
            st.error(f"Error saving file: {e}")

# Show saved history in the UI
if st.session_state.saved_data:
    st.markdown("### Simulation History")
    df = pd.DataFrame(st.session_state.saved_data)
    st.dataframe(df)

# Run simulation button
if st.button("Run the Simulation"):
    if st.session_state.saved_data:
        st.info(f"Running simulation for: {st.session_state.saved_data[-1]['Name of Simulation']}...")

        try:
            # Execute the bash script
            result = subprocess.run(
                ["bash", "script.sh"],
                capture_output=True,
                text=True
            )

            if result.returncode == 0:
                st.success("The program ran successfully!")
                st.text("Output:")
                st.code(result.stdout)
            else:
                st.error("The program encountered an error.")
                st.code(result.stderr)

        except Exception as e:
            st.error(f"Failed to run the program: {e}")
    else:
        st.warning("No settings saved yet. Fill the form first.")