from keras import layers
import keras
import tensorflow as tf
from keras.models import Model

def ResNet(input_seq_len=600, filters=512, \
           num_dilation_layers=8, dilation_rates=[2,4,8,16,32,32,32,32], \
            conv1_kernel_size=7, dilation_kernel_size=3,dropout_rate=None,
            activation='relu',batch_norm=False,initializer=None):
    
    print("activation: ", activation)
    
    if activation == 'silu':
        activation = tf.keras.activations.silu
        
    inp = layers.Input(shape=(input_seq_len, 4), name='sequence')
    
    if initializer != None:
        x = keras.layers.Conv1D(filters, 
                        kernel_size=conv1_kernel_size, 
                        padding='same', 
                        activation=activation,
                        name='conv_1',\
                        kernel_initializer=initializer,
                        bias_initializer='zeros')(inp)

    else:
        x = keras.layers.Conv1D(filters, 
                                kernel_size=conv1_kernel_size, 
                                padding='same', 
                                activation=activation,
                                name='conv_1')(inp)
    
    if batch_norm:
        print("using batch norm")
        x = tf.keras.layers.BatchNormalization()(x)
    if dropout_rate is not None:
        print("using dropout with rate: ", dropout_rate)
        x = tf.keras.layers.Dropout(dropout_rate)(x)

    for i in range(1, num_dilation_layers+1):
        if initializer != None:
            conv_x = keras.layers.Conv1D(filters, 
                            kernel_size=dilation_kernel_size, 
                            padding='same', 
                            activation=activation, 
                            dilation_rate=dilation_rates[i-1],
                            name='res_conv_' + str(i),\
                            kernel_initializer=initializer,
                            bias_initializer='zeros')(x)
        else:
            conv_x = keras.layers.Conv1D(filters, 
                                        kernel_size=dilation_kernel_size, 
                                        padding='same', 
                                        activation=activation, 
                                        dilation_rate=dilation_rates[i-1],
                                        name='res_conv_' + str(i))(x)
        
        x = keras.layers.add([conv_x, x], name='res_add_' + str(i))

        if batch_norm:
            x = tf.keras.layers.BatchNormalization()(x)

        if dropout_rate is not None:
            x = tf.keras.layers.Dropout(dropout_rate)(x)
        
    bottleneck = x     
    flattened_conv = keras.layers.GlobalAveragePooling1D()(bottleneck)
    if batch_norm:
        flattened_conv = tf.keras.layers.BatchNormalization()(flattened_conv)
    if initializer != None:
        counts_head_out = layers.Dense(1, name='main_counts_head_dev', activation='linear', kernel_initializer=initializer,bias_initializer='zeros')(flattened_conv)
    else:
        counts_head_out = layers.Dense(1, name='main_counts_head_dev', activation='linear')(flattened_conv)
    
    model = Model(
        inputs=[inp],
        outputs=[counts_head_out]
    )
    
    return model