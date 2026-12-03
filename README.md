# Islet Cartography – Multi-layered mapping of islets of Langerhans in health and disease
## Single-cell RNA-seq

This project will shed new light on the regulatory and functional architecture of the human pancreatic Islets of Langerhans with the aim of furthering the understanding of how it contributes to health and disease, most notably to diabetes.

In recent years, hundreds of human islet samples have been analysed with new high-throughput technologies, providing insight into single cell transcriptomes, spatial organisation, chromatin accessibility, etc. This project aims to collect, integrate, and jointly analyse these data sets with new data science methods to build a comprehensive map of the human islet.

The resulting web resource will be made publicly available for other researchers to pave the way for new insight that could lead to prevention, diagnosis and treatment of diabetes and other pancreas-related diseases.

## Status of project

The current status of the project, right now, is that the core atlas has been generated and annotated. However, as I am leaving, the remaining biological analysis will need to be carried out by someone else. To continue the biological analysis, please have a look at this :spiral_notepad:[README](handover/README.md) file, in the :open_file_folder: handover folder, which will introduce you to (hopefully) everything you will need to continue this project without having to go through all of my old scripts.

## Continuing this project

The original repository stays at `Isabellvse/islet_cartography_scrna` and is no longer maintained.
The project folder (`/work/islet_cartography_scrna`) and the data are in a shared UCloud project.
To continue the work, fork the repository and point the existing project folder at your fork.

### What the person continuing this project should do: 

1. **Start a job:** start a JupyterLab, RStudio or Terminal app and mount the drive/folder
   that contains `islet_cartography_scrna` and the data folders.

2. **Fork** the repository on GitHub: open
   https://github.com/Isabellvse/islet_cartography_scrna and click **Fork**.

3. **Point the project folder at your fork** (in the job's terminal):
   ```bash
   cd /work/islet_cartography_scrna
   git remote -v # view existing remotes
   git remote rename origin upstream # Rename remote from origin to upstream
   git remote -v # Verify that origin had been renamed to upstream
   git remote add origin https://github.com/<your-username>/islet_cartography_scrna.git # Add the remote named origin to your forked repository
   git remote get-url --all origin # Verify that the origin URL has been changed
   
   ```
4. **Set your own name and email** for this repository, so commits are not attributed
   to the previous owner:
   ```bash
   git config user.name "Your Name"
   git config user.email "your@email"
   git config user.name  # Should print your name
   git config user.email # Should print your e-mail


   ```

5. **Push** to your fork for the first time, push to origin main branch:
   ```bash
   git push -u origin main
   ```
   GitHub asks for your username and a personal access token
   (GitHub → Settings → Developer settings → Personal access tokens). No credentials are
   stored on UCloud, so you will be asked again in each new job.

Now you are ready to start working and committing! 
