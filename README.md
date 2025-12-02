# **Gene Differential Expression Explorer**

### **Building a Statistical Tool to Answer Neuroscientific Questions About Genetic Datasets**

This is an open-source statistical tool designed to analyze RNA-seq data. It calculates differential expression between control and treatment groups, generates interactive Volcano plots, and utilizes OpenAI's GPT models to provide biological context for significant genes.

*screen recording or screenshot here*

## **Features**

* Performs T-tests and calculates Log2 Fold Change (LFC) and FDR-adjusted P-values.  
* Dash/Plotly volcano plots allowing for detailed gene inspection.  
* Automatically fetches biological summaries for specific genes using OpenAI.  
* View and export tables of upregulated and downregulated genes.

## **Setup & Installation**

Follow these steps to get the project running locally.

### **1\. Clone and Environment**

Open your terminal and run the following to create a virtual environment:

\# Clone the repo (if you haven't yet)  
git clone \[https://github.com/romansth/differential-expression-explorer.git\](https://github.com/romansth/differential-expression-explorer.git)  
cd differential-expression-explorer

\# Create a virtual environment  
python \-m venv venv

\# Activate the environment  
\# Windows:  
venv\\Scripts\\activate  
\# Mac/Linux:  
source venv/bin/activate

### **2\. Install Dependencies**

Install the required libraries:

pip install \-r requirements.txt

### **3\. API Key Configuration**

To use the AI summary feature, you need an OpenAI API key.

1. Get your key from [OpenAI Platform](https://platform.openai.com/).  
2. Set it as an environment variable in your terminal before running the app:

**Mac/Linux:**

export OPENAI\_API\_KEY='your-key-here'

**Windows (cmd):**

set OPENAI\_API\_KEY=your-key-here

*(Alternatively, you can create a .env file if you configure python-dotenv, but the method above works out of the box).*

## **Usage**

1. Start the application:  
   python app.py

2. Open your browser to http://127.0.0.1:8056.  
3. **Upload Data:** Use the sample data provided in the datasets/ folder of this repository.  
4. **Select Groups:** Assign columns to "Group A" (Control) and "Group B" (Condition).  
5. **Run Analysis:** Click the run button to generate plots and gene lists.

## **License**

This project is open-source and available under the MIT License. See the [LICENSE](LICENSE) file for details.